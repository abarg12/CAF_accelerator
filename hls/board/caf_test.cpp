/*
 * Self checking testbench for the board version of the CAF: the opt3
 * testbench, with the inputs packed into one buffer and the map read back
 * column major, as the AXI interfaces in caf.h lay them out.
 *
 * It builds a noise-like transmit signal, makes a receive signal that is a
 * delayed and Doppler shifted copy with noise added, and runs the CAF. Two
 * checks are made:
 *
 *   1. The peak of the range-Doppler map sits at the delay and Doppler that
 *      were put into the receive signal.
 *   2. Every output matches a reference CAF computed directly from the
 *      correlation sum in double precision (no FFT).
 *
 * Differences from the baseline's testbench: the signals are scaled and
 * quantized to 8 bits, and the reference is computed from the quantized
 * signals, so the error is that of the fixed point core. The Doppler step is
 * not a multiple of the phase table's step, so the test covers the error of
 * the table.
 *
 * Returns 0 on success, which is what Vitis HLS C simulation expects.
 */

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "caf.h"

const double PI = 3.14159265358979323846;
const double SAMPLE_RATE = 1000000.0;
const double FREQ_STEP = 3700.0;
const int TARGET_DELAY_IN_SAMPLES = 40;
// Doppler bins range from -NUM_OF_FREQ_BINS/2 + 1 to NUM_OF_FREQ_BINS/2, so
// keep the target inside the map when it is built with fewer bins
const int TARGET_DOPPLER_IN_BINS = NUM_OF_FREQ_BINS / 2 - 1 < 12 ? NUM_OF_FREQ_BINS / 2 - 1 : 12;
const double NOISE_AMPLITUDE = 0.1;
const double TOLERANCE = 1e-3;
const double RECEIVE_SCALE = 0.5; // keeps the receive signal inside [-1, 1)

/* Uniform random value in [-1, 1) */
double random_value() {
	return 2.0 * rand() / (RAND_MAX + 1.0) - 1.0;
}

/* Quantize to 8 bits, limited to +/-127/128 */
double quantize(double value) {
	double scaled = floor(value * 128 + 0.5);
	return (scaled > 127 ? 127 : scaled < -127 ? -127 : scaled) / 128;
}

int main() {
	// Quantized signals as double, and the same values as the core's inputs
	static double transmit_real[NUM_OF_SAMPLES], transmit_imag[NUM_OF_SAMPLES];
	static double receive_real[NUM_OF_SAMPLES], receive_imag[NUM_OF_SAMPLES];
	static INPUT_TYPE signals[4 * NUM_OF_SAMPLES];
	static OUTPUT_TYPE map_words[NUM_OF_FREQ_BINS * NUM_OF_SAMPLES];
	// The map in the row major layout of the other designs, as doubles
	static double range_doppler_map[NUM_OF_SAMPLES * NUM_OF_FREQ_BINS];

	srand(1);
	for (int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
		transmit_real[sample] = quantize(random_value());
		transmit_imag[sample] = quantize(random_value());
	}

	// Receive signal: circular delay, Doppler shift, additive noise
	double target_doppler_hz = TARGET_DOPPLER_IN_BINS * FREQ_STEP;
	for (int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
		int delayed = (sample - TARGET_DELAY_IN_SAMPLES + NUM_OF_SAMPLES) % NUM_OF_SAMPLES;
		double phase = 2 * PI * target_doppler_hz * sample / SAMPLE_RATE;
		double real = transmit_real[delayed] * cos(phase) - transmit_imag[delayed] * sin(phase)
		            + NOISE_AMPLITUDE * random_value();
		double imag = transmit_real[delayed] * sin(phase) + transmit_imag[delayed] * cos(phase)
		            + NOISE_AMPLITUDE * random_value();
		receive_real[sample] = quantize(RECEIVE_SCALE * real);
		receive_imag[sample] = quantize(RECEIVE_SCALE * imag);
	}
	for (int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
		signals[sample] = transmit_real[sample];
		signals[NUM_OF_SAMPLES + sample] = transmit_imag[sample];
		signals[2 * NUM_OF_SAMPLES + sample] = receive_real[sample];
		signals[3 * NUM_OF_SAMPLES + sample] = receive_imag[sample];
	}

	PHASE_TYPE doppler_step = (unsigned int)floor(FREQ_STEP / SAMPLE_RATE * 4294967296.0 + 0.5);
	cross_ambiguity(signals, doppler_step, map_words);
	for (int row = 0; row < NUM_OF_SAMPLES; row++) {
		for (int column = 0; column < NUM_OF_FREQ_BINS; column++) {
			int word = map_words[column * NUM_OF_SAMPLES + row].to_int();
			range_doppler_map[row * NUM_OF_FREQ_BINS + column] = word / double(1 << DTYPE_FRACTION_BITS);
		}
	}

	// Check 1: peak location
	int peak_row = 0, peak_column = 0;
	for (int row = 0; row < NUM_OF_SAMPLES; row++) {
		for (int column = 0; column < NUM_OF_FREQ_BINS; column++) {
			if (range_doppler_map[row * NUM_OF_FREQ_BINS + column] >
			    range_doppler_map[peak_row * NUM_OF_FREQ_BINS + peak_column]) {
				peak_row = row;
				peak_column = column;
			}
		}
	}
	// Column k corresponds to a target Doppler of (k - NUM_OF_FREQ_BINS/2 + 1) bins
	int peak_doppler_in_bins = peak_column - NUM_OF_FREQ_BINS / 2 + 1;
	printf("Target placed at  delay %d samples, Doppler %d bins\n",
	       TARGET_DELAY_IN_SAMPLES, TARGET_DOPPLER_IN_BINS);
	printf("CAF peak found at delay %d samples, Doppler %d bins\n", peak_row, peak_doppler_in_bins);
	bool peak_is_correct = (peak_row == TARGET_DELAY_IN_SAMPLES)
	                    && (peak_doppler_in_bins == TARGET_DOPPLER_IN_BINS);

	// Check 2: compare against the direct correlation sum
	double max_error = 0.0;
	static double shifted_real[NUM_OF_SAMPLES], shifted_imag[NUM_OF_SAMPLES];
	for (int freq_bin = 0; freq_bin < NUM_OF_FREQ_BINS; freq_bin++) {
		double freq_shift = (freq_bin - NUM_OF_FREQ_BINS / 2) * FREQ_STEP;
		for (int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
			double phase = 2 * PI * freq_shift * sample / SAMPLE_RATE;
			shifted_real[sample] = receive_real[sample] * cos(phase) - receive_imag[sample] * sin(phase);
			shifted_imag[sample] = receive_real[sample] * sin(phase) + receive_imag[sample] * cos(phase);
		}
		int column = NUM_OF_FREQ_BINS - 1 - freq_bin;
		for (int delay = 0; delay < NUM_OF_SAMPLES; delay++) {
			double sum_real = 0.0;
			for (int sample = 0; sample < NUM_OF_SAMPLES; sample++) {
				int shifted_index = (sample + delay) % NUM_OF_SAMPLES;
				// real part of conj(transmit) * shifted receive
				sum_real += transmit_real[sample] * shifted_real[shifted_index]
				          + transmit_imag[sample] * shifted_imag[shifted_index];
			}
			double expected = sum_real / NUM_OF_SAMPLES;
			double error = fabs(expected - range_doppler_map[delay * NUM_OF_FREQ_BINS + column]);
			if (error > max_error) {
				max_error = error;
			}
		}
	}
	printf("Largest difference from the reference CAF: %g (tolerance %g)\n", max_error, TOLERANCE);
	bool values_are_correct = max_error < TOLERANCE;

	if (peak_is_correct && values_are_correct) {
		printf("PASS\n");
		return 0;
	}
	printf("FAIL\n");
	return 1;
}
