/*
 * Cross Ambiguity Function (CAF), optimization 1 of 3: butterflies at II=1.
 *
 *     X(v) = IFFT( conj(FFT(x)) * FFT(y * exp(2j*pi*v*m / Fs)) ) / N
 *
 * Starts from hls/baseline. The FFT in fft.cpp does one butterfly per cycle.
 * Everything else is still the baseline's: float data, and a frequency shift
 * that calls std::cos and std::sin for every sample.
 *
 * Samples are written into the FFT's memory banks at their bit reversed
 * address, so the baseline's separate bit reversal pass is not needed. The
 * inverse FFT uses IFFT(X) = conj(FFT(conj(X))).
 */

#include <cmath>
#include "caf.h"

void cross_ambiguity(
    DTYPE transmit_real[NUM_OF_SAMPLES],
    DTYPE transmit_imag[NUM_OF_SAMPLES],
    DTYPE receive_real[NUM_OF_SAMPLES],
    DTYPE receive_imag[NUM_OF_SAMPLES],
    DTYPE freq_step,
    DTYPE sample_rate,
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
		unsigned int index = reverse_bits(sample);
		spectrum_real[bank_of(index)][index / 2] = transmit_real[sample];
		spectrum_imag[bank_of(index)][index / 2] = transmit_imag[sample];
	}
	fft_stages(spectrum_real, spectrum_imag);
transmit_store_loop:
	for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
		transmit_fft_real[sample] = spectrum_real[bank_of(sample)][sample / 2];
		transmit_fft_imag[sample] = spectrum_imag[bank_of(sample)][sample / 2];
	}

freq_bin_loop:
	for (int freq_bin = 0; freq_bin < NUM_OF_FREQ_BINS; freq_bin++) {
		DTYPE freq_shift = (freq_bin - NUM_OF_FREQ_BINS / 2) * freq_step;
		DTYPE phase_step = 6.283185307178f * freq_shift / sample_rate;

		// Frequency shift, as in the baseline
	shift_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
			DTYPE phase_shift = phase_step * sample;
			DTYPE c = std::cos(phase_shift);
			DTYPE s = std::sin(phase_shift);
			unsigned int index = reverse_bits(sample);
			spectrum_real[bank_of(index)][index / 2] = receive_real[sample] * c - receive_imag[sample] * s;
			spectrum_imag[bank_of(index)][index / 2] = receive_real[sample] * s + receive_imag[sample] * c;
		}

		fft_stages(spectrum_real, spectrum_imag);

		// conj(transmit_fft) * receive_fft, conjugated again for the inverse FFT
	multiply_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
			DTYPE real = spectrum_real[bank_of(sample)][sample / 2];
			DTYPE imag = spectrum_imag[bank_of(sample)][sample / 2];
			unsigned int index = reverse_bits(sample);
			product_real[bank_of(index)][index / 2] =
			    transmit_fft_real[sample] * real + transmit_fft_imag[sample] * imag;
			product_imag[bank_of(index)][index / 2] =
			    transmit_fft_imag[sample] * real - transmit_fft_real[sample] * imag;
		}

		fft_stages(product_real, product_imag);

		// Keep the real part, scaled by 1/N for the inverse FFT and 1/N for
		// the CAF. The Doppler axis is flipped, as in np.fliplr().
		int column = NUM_OF_FREQ_BINS - 1 - freq_bin;
	output_loop:
		for (unsigned int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
			range_doppler_map[sample * NUM_OF_FREQ_BINS + column] =
			    product_real[bank_of(sample)][sample / 2] / (NUM_OF_SAMPLES * NUM_OF_SAMPLES);
		}
	}
}
