/*
 * Optimization 1: one butterfly per clock cycle (II=1).
 *
 * The baseline starts a butterfly only every 25 cycles, because the tool
 * cannot tell that the butterflies of a stage use different samples. Three
 * changes are needed together to reach II=1:
 *
 *   - Each stage is one loop over all N/2 butterflies, and a dependence
 *     pragma says they do not depend on each other.
 *   - The samples are split into two memory banks by the parity of their
 *     index. The two samples of a butterfly differ in exactly one bit, so
 *     they are always in different banks, and each bank needs only one read
 *     and one write per cycle.
 *   - The twiddle factors come from a ROM, since every butterfly in the loop
 *     can need a different one.
 */

#include "caf.h"
#include "twiddles.h"

void fft_stages(DTYPE real[2][BANK_SIZE], DTYPE imag[2][BANK_SIZE]) {
#pragma HLS inline off
#pragma HLS array_partition variable=real complete dim=1
#pragma HLS array_partition variable=imag complete dim=1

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

			DTYPE real0 = real[0][address0], imag0 = imag[0][address0];
			DTYPE real1 = real[1][address1], imag1 = imag[1][address1];
			DTYPE upper_real = upper_in_bank1 ? real1 : real0;
			DTYPE upper_imag = upper_in_bank1 ? imag1 : imag0;
			DTYPE lower_real = upper_in_bank1 ? real0 : real1;
			DTYPE lower_imag = upper_in_bank1 ? imag0 : imag1;

			// lower * W
			DTYPE w_real = twiddle_real[twiddle];
			DTYPE w_imag = twiddle_imag[twiddle];
			DTYPE product_real = lower_real * w_real - lower_imag * w_imag;
			DTYPE product_imag = lower_real * w_imag + lower_imag * w_real;

			DTYPE sum_real = upper_real + product_real;
			DTYPE sum_imag = upper_imag + product_imag;
			DTYPE difference_real = upper_real - product_real;
			DTYPE difference_imag = upper_imag - product_imag;

			real[0][address0] = upper_in_bank1 ? difference_real : sum_real;
			imag[0][address0] = upper_in_bank1 ? difference_imag : sum_imag;
			real[1][address1] = upper_in_bank1 ? sum_real : difference_real;
			imag[1][address1] = upper_in_bank1 ? sum_imag : difference_imag;
		}
	}
}
