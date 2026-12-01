#ifndef CAF_H_
#define CAF_H_

typedef float DTYPE;

#define LOG2_NUM_OF_SAMPLES 8                    /* Number of FFT stages */
#define NUM_OF_SAMPLES (1 << LOG2_NUM_OF_SAMPLES) /* Samples per signal = FFT size */
#define BANK_SIZE (NUM_OF_SAMPLES / 2)
/* Doppler bins. run_hls.tcl overrides this with -DNUM_OF_FREQ_BINS=<n>
 * (even) so that C/RTL co-simulation finishes quickly. */
#ifndef NUM_OF_FREQ_BINS
#define NUM_OF_FREQ_BINS 256
#endif

/* Top level function: Cross Ambiguity Function. Same interface and output as
 * hls/baseline. */
void cross_ambiguity(
    DTYPE transmit_real[NUM_OF_SAMPLES],
    DTYPE transmit_imag[NUM_OF_SAMPLES],
    DTYPE receive_real[NUM_OF_SAMPLES],
    DTYPE receive_imag[NUM_OF_SAMPLES],
    DTYPE freq_step,
    DTYPE sample_rate,
    DTYPE range_doppler_map[NUM_OF_SAMPLES * NUM_OF_FREQ_BINS]);

/*
 * In place radix-2 FFT stages. Sample i lives in bank bank_of(i) at address
 * i / 2. The input must be loaded in bit reversed order; the output is in
 * natural order.
 */
void fft_stages(DTYPE real[2][BANK_SIZE], DTYPE imag[2][BANK_SIZE]);

/* Index with its bits in reverse order */
inline unsigned int reverse_bits(unsigned int input) {
	unsigned int reversed = 0;
	for (int bit = 0; bit < LOG2_NUM_OF_SAMPLES; bit++) {
#pragma HLS unroll
		reversed = (reversed << 1) | (input & 1);
		input >>= 1;
	}
	return reversed;
}

/* Bank of a sample: XOR of all the bits of its index */
inline unsigned int bank_of(unsigned int index) {
	unsigned int parity = 0;
	for (int bit = 0; bit < LOG2_NUM_OF_SAMPLES; bit++) {
#pragma HLS unroll
		parity ^= (index >> bit) & 1;
	}
	return parity;
}

#endif
