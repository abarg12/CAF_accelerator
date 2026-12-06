/*
 * The fixed point FFT of optimization 2, working on NUM_OF_LANES signals at
 * once. The lanes run in step, so they share the loop counters, addresses,
 * and twiddle ROM. Only the butterflies and the memories are copied.
 */

#include "caf.h"
#include "tables.h"

void fft_stages(
    DTYPE real[NUM_OF_LANES][2][BANK_SIZE],
    DTYPE imag[NUM_OF_LANES][2][BANK_SIZE],
    bool halve) {
#pragma HLS inline off
#pragma HLS array_partition variable=real complete dim=1
#pragma HLS array_partition variable=real complete dim=2
#pragma HLS array_partition variable=imag complete dim=1
#pragma HLS array_partition variable=imag complete dim=2

stage_loop:
	for (int stage = 0; stage < LOG2_NUM_OF_SAMPLES; stage++) {
		// A stage reads what the previous one wrote, so the pipeline must
		// drain between stages. Flattening the loops would remove that.
#pragma HLS loop_flatten off
		unsigned int span = 1u << stage; // distance between butterfly inputs

	butterfly_loop:
		for (unsigned int butterfly = 0; butterfly < BANK_SIZE; butterfly++) {
#pragma HLS pipeline II=1
#pragma HLS dependence variable=real type=inter dependent=false
#pragma HLS dependence variable=imag type=inter dependent=false
			unsigned int position = butterfly & (span - 1); // position in its sub-DFT
			unsigned int upper = ((butterfly >> stage) << (stage + 1)) | position;
			unsigned int lower = upper + span;
			unsigned int twiddle = position << (LOG2_NUM_OF_SAMPLES - 1 - stage);

			// upper and lower are in different banks; find which is which
			bool upper_in_bank1 = bank_of(upper);
			unsigned int address0 = (upper_in_bank1 ? lower : upper) / 2;
			unsigned int address1 = (upper_in_bank1 ? upper : lower) / 2;

			FACTOR_TYPE w_real = factor(twiddle_real[twiddle]);
			FACTOR_TYPE w_imag = factor(twiddle_imag[twiddle]);

		lane_loop:
			for (int lane = 0; lane < NUM_OF_LANES; lane++) {
#pragma HLS unroll
				DTYPE real0 = real[lane][0][address0], imag0 = imag[lane][0][address0];
				DTYPE real1 = real[lane][1][address1], imag1 = imag[lane][1][address1];
				DTYPE upper_real = upper_in_bank1 ? real1 : real0;
				DTYPE upper_imag = upper_in_bank1 ? imag1 : imag0;
				DTYPE lower_real = upper_in_bank1 ? real0 : real1;
				DTYPE lower_imag = upper_in_bank1 ? imag0 : imag1;

				// lower * W
				DTYPE product_real = lower_real * w_real - lower_imag * w_imag;
				DTYPE product_imag = lower_real * w_imag + lower_imag * w_real;

				DTYPE sum_real = butterfly_output(WIDE_TYPE(upper_real) + WIDE_TYPE(product_real), halve);
				DTYPE sum_imag = butterfly_output(WIDE_TYPE(upper_imag) + WIDE_TYPE(product_imag), halve);
				DTYPE difference_real = butterfly_output(WIDE_TYPE(upper_real) - WIDE_TYPE(product_real), halve);
				DTYPE difference_imag = butterfly_output(WIDE_TYPE(upper_imag) - WIDE_TYPE(product_imag), halve);

				real[lane][0][address0] = upper_in_bank1 ? difference_real : sum_real;
				imag[lane][0][address0] = upper_in_bank1 ? difference_imag : sum_imag;
				real[lane][1][address1] = upper_in_bank1 ? sum_real : difference_real;
				imag[lane][1][address1] = upper_in_bank1 ? sum_imag : difference_imag;
			}
		}
	}
}
