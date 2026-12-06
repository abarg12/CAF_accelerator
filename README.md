# CAF Accelerator

FPGA acceleration of the radar Cross Ambiguity Function (CAF) with Vitis HLS,
compared against a CPU baseline.

## CPU baseline

The Python baseline in `baseline/` is the software reference model. It follows
the prototype in Figure 4 of Long et al., "Hardware-in-the-Loop Simulation with
PYNQ for Radar Applications" (GNU Radio Conference 2025), and computes

    X(v) = IFFT( conj(FFT(x)) * FFT(y * exp(2j*pi*v*m / Fs)) ) / N

for every Doppler bin `v`, where `x` is the transmit signal and `y` is the
receive signal.

| File | Purpose |
| --- | --- |
| `baseline/caf_baseline.py` | The CAF itself, one function: `cross_ambiguity` |
| `baseline/run_baseline.py` | Simulates the FM transmit signal and a receive signal with a target, clutter, and noise; plots a range-Doppler map and times the CAF from 8x8 to 256x256 bins |
| `tests/test_caf_baseline.py` | Checks that the CAF recovers known targets and clutter, and that the FM signal is band limited |

### Running it

The Python environment is managed with `venv`. Create it once from the repo root:

    python3 -m venv .venv
    source .venv/bin/activate        # Windows: .venv\Scripts\activate
    pip install -r requirements.txt

Then, with the environment activated:

    python baseline/run_baseline.py
    python -m pytest tests

Run `deactivate` to leave the environment. The `.venv/` folder is ignored by
git, so each machine builds its own from `requirements.txt`.

### Simulated scenario

`run_baseline.py` builds a scenario like the paper's (Sections 2.5 and 2.6,
Figure 11):

- **Transmit signal:** a simulated FM broadcast signal (75 kHz deviation,
  53 kHz stereo multiplex baseband, about 256 kHz wide). The paper records a
  real FM station with an SDR instead.
- **Target:** one moving target at 10 km with a 12 kHz Doppler shift.
- **Stationary clutter:** four zero Doppler returns at 3, 16.5, 24, and
  31.5 km.
- **Noise:** complex Gaussian noise at 0 dB SNR relative to the target. The
  256 sample CAF has about 24 dB of processing gain, so the target stays well
  above the noise.

The sample rate is 1 MHz, so each range bin is 150 m and 256 bins cover
38 km. The Doppler extent is 64 kHz (+/-32 kHz, 250 Hz per bin), set apart
from `Fs/N` as in Eq. 1. The true Doppler resolution is `Fs/N` = 3.9 kHz, so
a target spreads over several Doppler bins.

Two plots are saved. `range_doppler_map.png` shows `|CAF|` in dB relative
to the peak, drawn as one flat square per bin with no interpolation.
`range_doppler_map_cuts.png` shows the row (Doppler cut) and the column (range
cut) of the map through the detected target, drawn as steps, one per bin.
The map looks smooth because neighboring bins hold similar values: a target
spans about 16 Doppler bins (3.9 kHz resolution / 250 Hz bins) and about 4
range bins (the FM signal's ~590 m range resolution / 150 m bins). The target is detected as the
strongest return outside the zero Doppler clutter band. The FPGA core outputs the real part of the CAF, as in the paper. The
magnitude is used only for plotting, because the real part swings with the
phase of each return.

With only 256 samples the FM signal's own sidelobes sit roughly 10 to 15 dB
below a peak, which is why the background is not flat. Clutter much stronger
than the target would hide it in those sidelobes. Real passive radars remove
clutter before the CAF to deal with this.

The tests keep using the white noise transmit signal, because its one bin
peak makes exact delay and Doppler checks easy.

`cross_ambiguity` returns the complex range-Doppler map with shape
`(num_of_samples, num_of_freq_bins)`. Row `d` is a delay of `d / Fs`
seconds, and column `k` is a target Doppler of
`(k - num_of_freq_bins/2 + 1) * freq_step` Hz.

## HLS baseline

Each HLS design lives in its own folder under `hls/`, with its own copy of
the sources, its own `run_hls.tcl`, and its own Vitis project, so every
version stays buildable and its results can be compared side by side. To
start an optimization, copy the sources of the version it builds on into a
new folder and make the changes there.

The Vitis HLS baseline in `hls/baseline/` is a direct C++ port of the Python reference
model, with no HLS pragmas. It gives the starting latency and resource numbers
that later optimizations are measured against.

| File | Purpose |
| --- | --- |
| `hls/baseline/caf.cpp` | Top function `cross_ambiguity`: frequency shift, FFT cross correlation, range-Doppler map |
| `hls/baseline/fft.cpp` | Radix-2 FFT and inverse FFT |
| `hls/baseline/caf.h` | Sizes (256 samples, 256 Doppler bins), data type, and prototypes |
| `hls/baseline/caf_test.cpp` | Self checking testbench |
| `hls/baseline/run_hls.tcl` | C simulation, C synthesis, and C/RTL co-simulation for the PYNQ-Z2 (xc7z020clg400-1) at 100 MHz |

### Running it

From the `hls/baseline/` folder:

    vitis-run --mode hls --tcl run_hls.tcl

This runs C simulation, C synthesis, and C/RTL co-simulation in
`caf_8bins.proj`. The synthesis report is in
`caf_8bins.proj/solution/syn/report/csynth.rpt` and the measured latency
in `caf_8bins.proj/solution/sim/report/cross_ambiguity_cosim.rpt`. Each
number of Doppler bins gets its own project, so a new size does not erase the
results of another.

The design is built with 8 Doppler bins instead of 256, because
co-simulating all 256 bins takes hours. Every Doppler bin does the same work,
so the full design's latency is about 256 / 8 = 32 times the measured
latency. Set `CAF_FREQ_BINS` to build a different size:

    CAF_FREQ_BINS=256 vitis-run --mode hls --tcl run_hls.tcl

Co-simulation of the 8 bin build takes 669,881 cycles (6.70 ms at 100 MHz),
which extrapolates to about 20.4 million cycles (204 ms) for 256 bins. Use the
co-simulated latency, not the one in the synthesis report: that one is a worst
case that multiplies the maximum trip counts of both FFT loops, and is 84
times too high.

The testbench also runs without Vitis:

    g++ -o caf_test caf.cpp fft.cpp caf_test.cpp && ./caf_test

## The three optimizations

Each of these three folders starts from the one before it, the first from the
baseline, and adds one optimization, so together they show what each step
contributes. Each has its own sources, testbench, and Vitis project.

| Folder | Adds |
| --- | --- |
| `hls/opt1_butterflies/` | One butterfly per cycle (II=1) |
| `hls/opt2_fixed_point/` | Fixed point arithmetic and 8 bit inputs |
| `hls/opt3_parallel_bins/` | Several Doppler bins computed in parallel |

1. **Butterflies at II=1.** The baseline starts a butterfly every 25 cycles.
   Reaching II=1 takes three changes together: a `dependence` pragma, samples
   split into two memory banks so that a butterfly's inputs never compete for
   a port, and a twiddle ROM. Samples are loaded at their bit reversed
   address, so there is no bit reversal pass. The rest is still the baseline's:
   float, and `std::cos` and `std::sin` in the frequency shift.
2. **Fixed point and 8 bit inputs.** Inputs are 8 bits, like an RTL-SDR's
   ADC, and the core uses 18 bits, which fits the DSP48 multiplier. The
   frequency shift reads cos and sin from a table, so it can also start a
   sample every cycle. The forward FFT halves its values in every stage and
   the inverse FFT does not scale, which keeps every value below 2; the
   formats and the reason are in `caf.h`. Inputs must stay within +/-127/128.
   `doppler_step` replaces the `freq_step` and `sample_rate` arguments, so the
   core has no float arithmetic.
3. **Parallel Doppler bins.** Doppler bins are independent, so `NUM_OF_LANES`
   of them (8 by default) are computed at once. The lanes run in step and
   share the counters, addresses, twiddle ROM, and input reads. The output
   map is still written one value per cycle.

In C simulation with g++, the largest difference from the double precision
reference is 3.2e-6 for opt1 and 3.7e-4 for opt2 and opt3 (256 bins, tolerance
1e-3). Over 100 runs of the paper-like scenario, quantized to 8 bits, opt2 and
opt3 differ from the Python CAF by at most 0.45% of the map's peak. Their
outputs are identical to each other bit for bit.

### Results

Measured with Vitis 2025.1 for 8 Doppler bins at 100 MHz (November 30, 2026).
Cycles are from C/RTL co-simulation, which all four designs pass. Resources are
synthesis estimates for the xc7z020, before place and route.

| Design | Cycles | Time | Speedup | DSP | LUT | FF | BRAM |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `baseline` | 669,881 | 6.699 ms | 1.0x | 88 (40%) | 20,099 (37%) | 11,660 (10%) | 8 (2%) |
| `opt1_butterflies` | 117,351 | 1.174 ms | 5.7x | 66 (30%) | 14,411 (27%) | 8,539 (8%) | 18 (6%) |
| `opt2_fixed_point` | 25,487 | 0.255 ms | 26.3x | 12 (5%) | 3,054 (5%) | 2,044 (1%) | 13 (4%) |
| `opt3_parallel_bins` (8 lanes) | 6,390 | 0.064 ms | 104.8x | 96 (43%) | 16,776 (31%) | 9,389 (8%) | 76 (27%) |

Every pipelined loop in the three optimizations reaches II=1, and the
estimated Fmax is about 138 MHz for all four designs.

The full 256 x 256 map, also from C/RTL co-simulation (December 1, 2026):

| Design | Cycles | Time | DSP | LUT | FF | BRAM |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `opt1_butterflies` | 3,702,439 | 37.02 ms | 66 (30%) | 14,417 (27%) | 8,559 (8%) | 18 (6%) |
| `opt2_fixed_point` | 765,519 | 7.66 ms | 14 (6%) | 3,060 (5%) | 2,064 (1%) | 13 (4%) |
| `opt3_parallel_bins`, 2 lanes | 417,231 | 4.17 ms | 26 (11%) | 5,159 (9%) | 3,334 (3%) | 22 (7%) |
| `opt3_parallel_bins`, 4 lanes | 242,319 | 2.42 ms | 50 (22%) | 9,153 (17%) | 5,437 (5%) | 40 (14%) |
| `opt3_parallel_bins`, 8 lanes | 154,863 | 1.55 ms | 98 (44%) | 16,862 (31%) | 9,587 (9%) | 76 (27%) |
| `opt3_parallel_bins`, 16 lanes | 111,135 | 1.11 ms | 194 (88%) | 32,252 (60%) | 18,079 (16%) | 148 (52%) |

The baseline's 256 bin co-simulation has not finished. Extended from its 8 bin
run, it takes about 20.4 million cycles (204 ms); the same method predicted
the opt1 and opt2 cycle counts above exactly.

For comparison, the Python baseline takes 4.05 ms on an Intel Core 7 240H
laptop, and the paper's PYNQ-Z2 core takes 6.127 ms. The paper's time is
measured on the board, while these are simulated, with no AXI interfaces or
data transfer, so the two are not like for like.

In opt3, writing the output map takes about 43% of the cycles, because it is
written one value per cycle.

### Running them

From `hls/`, with Vitis set up:

    ./run_all.sh                      # all three and the baseline, 8 bins
    ./run_all.sh opt2_fixed_point     # only the folders named
    python3 compare_results.py        # every design's results in one table

`CAF_FREQ_BINS` sets the number of Doppler bins and `CAF_LANES` the number of
lanes in opt3, for example `CAF_FREQ_BINS=256 ./run_all.sh
opt3_parallel_bins`. For large sizes, name the folders to run, since
co-simulating the baseline or opt1 with 256 bins takes hours. Each combination gets its own project folder, so a new
run does not erase the results of another.

## Running on the board

`hls/board/` is `opt3_parallel_bins` (256 bins, 8 lanes) with AXI interfaces,
so the PYNQ-Z2's ARM can run it, as in Lab 3. The signals (four int8 arrays of
256 samples, values times 128) and the map (int32, the 18 bit value sign
extended, divided by 2^16) are in DDR (`m_axi`), and the buffer addresses,
`doppler_step`, and start/done are `s_axi_control` registers. The map is
written column major, one burst per Doppler column. The computation is the
same as opt3's, bit for bit.

| File | Purpose |
| --- | --- |
| `hls/board/run_hls.tcl` | C simulation, synthesis, co-simulation (skip with `CAF_SKIP_COSIM=1`), and IP export |
| `vivado/build.tcl` | Zynq PS + the IP at 100 MHz; writes `board/caf.bit`, `board/caf.hwh`, and `vivado/reports/` |
| `board/caf_host.ipynb` | PYNQ notebook: runs the paper-like scenario on the FPGA, checks every value against the Python CAF, times both on the ARM, and plots the maps |

Steps (on a machine with Vitis and Vivado 2025.1):

    cd hls/board && vitis-run --mode hls --tcl run_hls.tcl
    cd ../../vivado && vivado -mode batch -source build.tcl

Then copy `board/` (`caf.bit`, `caf.hwh`, `caf_host.ipynb`) and `baseline/`
to the board, for example into one folder under `/home/xilinx/jupyter_notebooks/`,
and run the notebook.

## References

- C. D. Long, T. Brant, L. Brand, and J. D. Ouellette, "Hardware-in-the-Loop
  Simulation with PYNQ for Radar Applications," Proceedings of the 15th GNU
  Radio Conference, 2025. The Python baseline and the CAF structure follow
  this paper.
- R. Kastner, J. Matai, and S. Neuendorffer, "Parallel Programming for FPGAs,"
  https://github.com/KastnerRG/pp4fpgas. The FFT in `hls/baseline/fft.cpp` is adapted
  from the `fft_sw` example in this repository, which is licensed under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The changes are
  listed at the top of that file.
