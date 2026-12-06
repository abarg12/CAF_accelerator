#ifndef CAF_H_
#define CAF_H_

#include <ap_fixed.h>
#include <ap_int.h>

#define LOG2_NUM_OF_SAMPLES 8                    /* Number of FFT stages */
#define NUM_OF_SAMPLES (1 << LOG2_NUM_OF_SAMPLES) /* Samples per signal = FFT size */
#define BANK_SIZE (NUM_OF_SAMPLES / 2)
#define LOG2_PHASE_TABLE_SIZE 10
#define PHASE_TABLE_SIZE (1 << LOG2_PHASE_TABLE_SIZE)
/* Doppler bins. run_hls.tcl overrides this with -DNUM_OF_FREQ_BINS=<n>
 * (even) so that C/RTL co-simulation finishes quickly. */
#ifndef NUM_OF_FREQ_BINS
#define NUM_OF_FREQ_BINS 256
#endif

/* Doppler bins computed at the same time. run_hls.tcl can override it. */
#ifndef NUM_OF_LANES
#define NUM_OF_LANES 8
#endif
#if NUM_OF_FREQ_BINS % NUM_OF_LANES != 0
#error "NUM_OF_FREQ_BINS must be a multiple of NUM_OF_LANES"
#endif

/*
 * Number formats.
 *
 * INPUT_TYPE    8 bit input samples in [-1, 1), like an RTL-SDR's 8 bit ADC.
 *               Inputs must stay within +/-127/128 (see below).
 * DTYPE         18 bit samples inside the design and in the output, in [-2, 2).
 * FACTOR_TYPE   18 bit twiddle and phase factors. 18 bits fits the DSP48
 *               multiplier input.
 * WIDE_TYPE     exact sum of two DTYPEs, with a spare bit for halving it.
 *
 * Why nothing overflows: a complex input with both parts at 127/128 has
 * magnitude 1.403. The forward FFT halves its values in every stage, so it
 * computes FFT/N, which is never larger than the input. The inverse FFT is
 * not scaled. Its values are partial sums of conj(X)*Y, and by the
 * Cauchy-Schwarz inequality those are at most 1.403^2 = 1.969, below 2. The
 * 1/N^2 scaling is then already done, so the output is the CAF itself.
 * An input of exactly -128/128 in both parts could reach 2 and wrap around.
 */
typedef ap_fixed<8, 1> INPUT_TYPE;
typedef ap_fixed<18, 2, AP_RND> DTYPE;
typedef ap_fixed<18, 2, AP_RND> FACTOR_TYPE;
typedef ap_fixed<21, 4> WIDE_TYPE;

/* Angle as a fraction of a full turn, 2^32 = one turn. Wraps by itself. */
typedef ap_uint<32> PHASE_TYPE;

/*
 * One output value in DDR: a DTYPE's 18 bits, sign extended to 32. The CAF
 * value is OUTPUT_TYPE / 2^DTYPE_FRACTION_BITS.
 */
typedef ap_int<32> OUTPUT_TYPE;
#define DTYPE_FRACTION_BITS 16

/*
 * Top level function: Cross Ambiguity Function, with AXI interfaces for the
 * board.
 *
 * Same computation as hls/opt3_parallel_bins. The CPU passes two DDR buffers
 * and doppler_step through the s_axi_control registers:
 *
 *   signals            4 x NUM_OF_SAMPLES bytes: transmit real, transmit
 *                      imaginary, receive real, receive imaginary. Each byte
 *                      is an int8 sample times 128, within +/-127.
 *   range_doppler_map  NUM_OF_FREQ_BINS x NUM_OF_SAMPLES OUTPUT_TYPEs, one
 *                      Doppler column after another (column major), so each
 *                      column is written as one burst. Element
 *                      [column * NUM_OF_SAMPLES + delay] is row delay, column
 *                      column of the map in hls/opt3_parallel_bins.
 *   doppler_step       the Doppler bin spacing as a phase step per sample:
 *                      round(freq_step / sample_rate * 2^32).
 */
void cross_ambiguity(
    const INPUT_TYPE signals[4 * NUM_OF_SAMPLES],
    PHASE_TYPE doppler_step,
    OUTPUT_TYPE range_doppler_map[NUM_OF_FREQ_BINS * NUM_OF_SAMPLES]);

/*
 * In place radix-2 FFT stages on NUM_OF_LANES signals at once, all in step.
 * Sample i of a signal lives in bank bank_of(i) at address
 * i / 2. The input must be loaded in bit reversed order; the output is in
 * natural order. If halve is true every stage divides by 2, so the result is
 * FFT / N.
 */
void fft_stages(
    DTYPE real[NUM_OF_LANES][2][BANK_SIZE],
    DTYPE imag[NUM_OF_LANES][2][BANK_SIZE],
    bool halve);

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

/* Nearest entry of the phase table to an angle */
inline ap_uint<LOG2_PHASE_TABLE_SIZE> phase_index(PHASE_TYPE phase) {
	PHASE_TYPE rounded = phase + (PHASE_TYPE(1) << (31 - LOG2_PHASE_TABLE_SIZE));
	return rounded >> (32 - LOG2_PHASE_TABLE_SIZE);
}

/* A table entry (integer, in steps of 2^-16) as a FACTOR_TYPE */
inline FACTOR_TYPE factor(int table_value) {
	FACTOR_TYPE result;
	result.range(17, 0) = ap_int<18>(table_value);
	return result;
}

/* A butterfly output, halved if asked, rounded to DTYPE */
inline DTYPE butterfly_output(WIDE_TYPE value, bool halve) {
	WIDE_TYPE halved = value >> 1;
	return halve ? DTYPE(halved) : DTYPE(value);
}

#endif
