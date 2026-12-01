/*
 * Cross Ambiguity Function (CAF), optimization 2 of 3: fixed point with 8 bit
 * inputs.
 *
 *     X(v) = IFFT( conj(FFT(x)) * FFT(y * exp(2j*pi*v*m / Fs)) ) / N
 *
 * Starts from hls/opt1_butterflies and keeps its structure. All the data is
 * fixed point (formats in caf.h). The frequency shift keeps its phase as a
 * 32 bit fraction of a turn and looks up cos and sin in a table, instead of
 * calling std::cos and std::sin, so it can start a sample every cycle.
 */

#include "caf.h"
#include "tables.h"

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
	DTYPE spectrum_real[2][BANK_SIZE], spectrum_imag[2][BANK_SIZE];
	DTYPE product_real[2][BANK_SIZE], product_imag[2][BANK_SIZE];
#pragma HLS array_partition variable=spectrum_real complete dim=1
#pragma HLS array_partition variable=spectrum_imag complete dim=1
#pragma HLS array_partition variable=product_real complete dim=1
#pragma HLS array_partition variable=product_imag complete dim=1

	// The transmit FFT is the same for every Doppler bin, so compute it once
transmit_load_loop:
	for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
		unsigned int index = reverse_bits(sample);
		spectrum_real[bank_of(index)][index / 2] = transmit_real[sample];
		spectrum_imag[bank_of(index)][index / 2] = transmit_imag[sample];
	}
	fft_stages(spectrum_real, spectrum_imag, true);
transmit_store_loop:
	for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
		transmit_fft_real[sample] = spectrum_real[bank_of(sample)][sample / 2];
		transmit_fft_imag[sample] = spectrum_imag[bank_of(sample)][sample / 2];
	}

freq_bin_loop:
	for (int freq_bin = 0; freq_bin < NUM_OF_FREQ_BINS; freq_bin++) {
		PHASE_TYPE phase_step = doppler_step * ap_int<32>(freq_bin - NUM_OF_FREQ_BINS / 2);
		PHASE_TYPE phase = 0;

		// Frequency shift, written straight into the FFT memory
	shift_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
			ap_uint<LOG2_PHASE_TABLE_SIZE> angle = phase_index(phase);
			ap_uint<LOG2_PHASE_TABLE_SIZE> quarter_turn_earlier = angle - PHASE_TABLE_SIZE / 4;
			FACTOR_TYPE c = factor(cos_table[angle]);
			FACTOR_TYPE s = factor(cos_table[quarter_turn_earlier]);
			phase += phase_step;

			INPUT_TYPE real = receive_real[sample];
			INPUT_TYPE imag = receive_imag[sample];
			unsigned int index = reverse_bits(sample);
			spectrum_real[bank_of(index)][index / 2] = real * c - imag * s;
			spectrum_imag[bank_of(index)][index / 2] = real * s + imag * c;
		}

		fft_stages(spectrum_real, spectrum_imag, true);

		// conj(transmit_fft) * receive_fft, conjugated again for the inverse FFT
	multiply_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
			DTYPE real = spectrum_real[bank_of(sample)][sample / 2];
			DTYPE imag = spectrum_imag[bank_of(sample)][sample / 2];
			DTYPE reference_real = transmit_fft_real[sample];
			DTYPE reference_imag = transmit_fft_imag[sample];
			unsigned int index = reverse_bits(sample);
			product_real[bank_of(index)][index / 2] = reference_real * real + reference_imag * imag;
			product_imag[bank_of(index)][index / 2] = reference_imag * real - reference_real * imag;
		}

		fft_stages(product_real, product_imag, false);

		// Keep the real part. It is already scaled (see caf.h). The Doppler
		// axis is flipped, as in np.fliplr().
		int column = NUM_OF_FREQ_BINS - 1 - freq_bin;
	output_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
#pragma HLS pipeline II=1
			range_doppler_map[sample * NUM_OF_FREQ_BINS + column] =
			    product_real[bank_of(sample)][sample / 2];
		}
	}
}
