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
new folder, rename the project in its `run_hls.tcl`, and make the changes
there:

    mkdir hls/pipeline_dft
    cp hls/baseline/*.cpp hls/baseline/*.h hls/baseline/run_hls.tcl hls/pipeline_dft/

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

The testbench also runs without Vitis:

    g++ -o caf_test caf.cpp fft.cpp caf_test.cpp && ./caf_test

## HLS optimized design

`hls/optimized/` computes the same range-Doppler map with the same
top-level interface and testbench as the baseline. It is built and run the
same way, from its own folder, into `caf_optimized.proj`. It uses
`hls::stream`, so unlike the baseline its testbench needs Vitis (`vitis-run`
C simulation) rather than plain g++.

| File | Purpose |
| --- | --- |
| `hls/optimized/caf.cpp` | Top function `cross_ambiguity` as a dataflow pipeline of five processes |
| `hls/optimized/fft.cpp` | Streaming radix-2 FFT with one butterfly per cycle |
| `hls/optimized/twiddles.h` | Twiddle factor ROM, written by `gen_twiddles.py` |
| `hls/optimized/caf.h` | Sizes, data types, and prototypes |
| `hls/optimized/caf_test.cpp` | Same self checking testbench as the baseline |
| `hls/optimized/run_hls.tcl` | Same flow as the baseline, project `caf_optimized.proj` |

The optimizations, against the baseline synthesis report:

1. **Twiddle factor ROM.** The baseline calls `std::cos` and `std::sin`
   (28 cycles each) for every butterfly group. The optimized FFT reads
   precomputed twiddles from a 128 entry ROM.
2. **Pipelined butterflies.** The baseline's butterfly loop runs at II=25,
   because the tool cannot prove that butterflies in one stage use different
   samples. Each stage is now one loop over all 128 butterflies at II=1, with
   a `dependence` pragma that states this.
3. **Banked FFT memory.** A butterfly reads and writes two samples, which
   needs four memory ports per cycle. The samples are split into two banks by
   the parity of their index. The two inputs of a butterfly differ in one
   bit, so they are always in different banks, and each bank needs only one
   read and one write per cycle.
4. **Free bit reversal.** Samples are written to their bit reversed address
   while the frame is loaded, instead of in a separate pass.
5. **Pipelined frequency shift, multiply, and output.** Every loop runs at
   II=1, and the divide by N^2 is a multiply by the exact power of two 1/N^2.
6. **Dataflow across Doppler bins.** Frequency shift, forward FFT, spectrum
   multiply, inverse FFT, and output are separate processes connected by
   streams, each looping over the Doppler bins. Different bins are in
   different processes at the same time.
7. **Shared FFT cores.** The transmit FFT goes through the forward FFT core
   as frame 0, before the shifted receive frames, so the design has two FFT
   cores instead of three. The inverse FFT uses the same code as the forward
   one, through IFFT(X) = conj(FFT(conj(X))).

The slowest process is each FFT, which takes about 256 cycles to load a
frame, 8 x (128 + pipeline depth) cycles for the stages, and 256 cycles to
write the result, so about 1,722 cycles per Doppler bin if nothing stalls.

As built, it does stall. C/RTL co-simulation of the 8 bin build measures
26,911 cycles, against 15,564 in the synthesis report. The multiply loop is
a stalling pipeline: when its input stream runs dry it freezes with the last
samples of a frame still inside, so the inverse FFT has to wait for the next
frame, and the two FFTs mostly take turns. A cycle model of this predicts
27,187 cycles at 8 bins (1% above co-simulation) and about 3,150 cycles per
extra bin, so about 0.81 million cycles (8.1 ms at 100 MHz) for 256 bins. In
the model, `#pragma HLS pipeline II=1 style=flp` on `multiply_loop`, or
streams at least 256 deep, brings that to about 0.44 million cycles
(4.4 ms). Neither has been tried in Vitis yet.

For comparison, the baseline takes an estimated 21.6 million cycles for 256
bins, counting real loop trip counts. Its synthesis report says 1.7 billion,
but that is a worst case that multiplies the maximum trip counts of both FFT
loops. The baseline has not been co-simulated.

## The three optimizations

These three folders are the main line of the project. Each one starts from the
one before it and adds one optimization, so together they show what each
step contributes. Each has its own sources, testbench, and Vitis project.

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
outputs are identical to each other bit for bit. None of the three has been
synthesized or co-simulated yet.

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
