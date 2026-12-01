/*
 * Cross Ambiguity Function (CAF), optimization 3 of 3: several Doppler bins
 * in parallel.
 *
 *     X(v) = IFFT( conj(FFT(x)) * FFT(y * exp(2j*pi*v*m / Fs)) ) / N
 *
 * Starts from hls/opt2_fixed_point. Doppler bins are independent, so
 * NUM_OF_LANES of them are computed at the same time. The lanes run in step:
 * they read the same receive sample, transmit spectrum value, and twiddle
 * factor, and differ only in their phase and their data. Only the output is
 * one value per cycle, because the map has one write port.
 */

#include "caf.h"
#include "tables.h"

/* cos and sin of an angle. rom_np asks for enough read ports for all lanes. */
static void phase_factor(PHASE_TYPE phase, FACTOR_TYPE &c, FACTOR_TYPE &s) {
#pragma HLS inline
#pragma HLS bind_storage variable=cos_table type=rom_np
	ap_uint<LOG2_PHASE_TABLE_SIZE> angle = phase_index(phase);
	ap_uint<LOG2_PHASE_TABLE_SIZE> quarter_turn_earlier = angle - PHASE_TABLE_SIZE / 4;
	c = factor(cos_table[angle]);
	s = factor(cos_table[quarter_turn_earlier]);
}

void cross_ambiguity(
    INPUT_TYPE transmit_real[NUM_OF_SAMPLES],
    INPUT_TYPE transmit_imag[NUM_OF_SAMPLES],
    INPUT_TYPE receive_real[NUM_OF_SAMPLES],
    INPUT_TYPE receive_imag[NUM_OF_SAMPLES],
    PHASE_TYPE doppler_step,
    DTYPE range_doppler_map[NUM_OF_SAMPLES * NUM_OF_FREQ_BINS]) {
	// All the FFTs share one core
#pragma HLS allocation function instances=fft_stages limit=1

	DTYPE transmit_fft_real[NUM_OF_SAMPLES], transmit_fft_imag[NUM_OF_SAMPLES];
	// FFT memories: one for the forward FFT, one for the inverse FFT
	DTYPE spectrum_real[NUM_OF_LANES][2][BANK_SIZE], spectrum_imag[NUM_OF_LANES][2][BANK_SIZE];
	DTYPE product_real[NUM_OF_LANES][2][BANK_SIZE], product_imag[NUM_OF_LANES][2][BANK_SIZE];
#pragma HLS array_partition variable=spectrum_real complete dim=1
#pragma HLS array_partition variable=spectrum_real complete dim=2
#pragma HLS array_partition variable=spectrum_imag complete dim=1
#pragma HLS array_partition variable=spectrum_imag complete dim=2
#pragma HLS array_partition variable=product_real complete dim=1
#pragma HLS array_partition variable=product_real complete dim=2
#pragma HLS array_partition variable=product_imag complete dim=1
#pragma HLS array_partition variable=product_imag complete dim=2

	// The transmit FFT is the same for every Doppler bin, so compute it once.
	// It runs in lane 0; the other lanes compute values that are not used.
transmit_load_loop:
	for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
		unsigned int index = reverse_bits(sample);
	transmit_lane_loop:
		for (int lane = 0; lane < NUM_OF_LANES; lane++) {
#pragma HLS unroll
			spectrum_real[lane][bank_of(index)][index / 2] = transmit_real[sample];
			spectrum_imag[lane][bank_of(index)][index / 2] = transmit_imag[sample];
		}
	}
	fft_stages(spectrum_real, spectrum_imag, true);
transmit_store_loop:
	for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
		transmit_fft_real[sample] = spectrum_real[0][bank_of(sample)][sample / 2];
		transmit_fft_imag[sample] = spectrum_imag[0][bank_of(sample)][sample / 2];
	}

group_loop:
	for (int first_bin = 0; first_bin < NUM_OF_FREQ_BINS; first_bin += NUM_OF_LANES) {
		PHASE_TYPE phase[NUM_OF_LANES], phase_step[NUM_OF_LANES];
#pragma HLS array_partition variable=phase complete
#pragma HLS array_partition variable=phase_step complete
		PHASE_TYPE first_step = doppler_step * ap_int<32>(first_bin - NUM_OF_FREQ_BINS / 2);
	phase_step_loop:
		for (int lane = 0; lane < NUM_OF_LANES; lane++) {
#pragma HLS pipeline II=1
			phase_step[lane] = first_step;
			phase[lane] = 0;
			first_step += doppler_step;
		}

		// Frequency shift, written straight into the FFT memory
	shift_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
			INPUT_TYPE real = receive_real[sample];
			INPUT_TYPE imag = receive_imag[sample];
			unsigned int index = reverse_bits(sample);
		shift_lane_loop:
			for (int lane = 0; lane < NUM_OF_LANES; lane++) {
#pragma HLS unroll
				FACTOR_TYPE c, s;
				phase_factor(phase[lane], c, s);
				phase[lane] += phase_step[lane];
				spectrum_real[lane][bank_of(index)][index / 2] = real * c - imag * s;
				spectrum_imag[lane][bank_of(index)][index / 2] = real * s + imag * c;
			}
		}

		fft_stages(spectrum_real, spectrum_imag, true);

		// conj(transmit_fft) * receive_fft, conjugated again for the inverse FFT
	multiply_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
			DTYPE reference_real = transmit_fft_real[sample];
			DTYPE reference_imag = transmit_fft_imag[sample];
			unsigned int index = reverse_bits(sample);
		multiply_lane_loop:
			for (int lane = 0; lane < NUM_OF_LANES; lane++) {
#pragma HLS unroll
				DTYPE real = spectrum_real[lane][bank_of(sample)][sample / 2];
				DTYPE imag = spectrum_imag[lane][bank_of(sample)][sample / 2];
				product_real[lane][bank_of(index)][index / 2] = reference_real * real + reference_imag * imag;
				product_imag[lane][bank_of(index)][index / 2] = reference_imag * real - reference_real * imag;
			}
		}

		fft_stages(product_real, product_imag, false);

		// Keep the real part. It is already scaled (see caf.h). The Doppler
		// axis is flipped, as in np.fliplr(). One lane is written at a time.
	output_lane_loop:
		for (int lane = 0; lane < NUM_OF_LANES; lane++) {
		output_loop:
			for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
				int column = NUM_OF_FREQ_BINS - 1 - (first_bin + lane);
				range_doppler_map[sample * NUM_OF_FREQ_BINS + column] =
				    product_real[lane][bank_of(sample)][sample / 2];
			}
		}
	}
}
