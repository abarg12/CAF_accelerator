# CAF Accelerator

FPGA acceleration of the radar Cross Ambiguity Function (CAF) with Vitis HLS,
for the PYNQ-Z2, compared against a Python CPU baseline.

| Folder | Contents |
| --- | --- |
| `baseline/` | Python CAF (`caf_baseline.py`) and the scenario and CPU benchmark (`run_baseline.py`) |
| `tests/` | Tests for the Python CAF |
| `hls/` | One folder per HLS design: `baseline`, `opt1_butterflies`, `opt2_fixed_point`, `opt3_parallel_bins`, and `board` (opt3 with AXI interfaces) |
| `vivado/` | Vivado script that builds the bitstream |
| `board/` | Bitstream, hardware handoff, and PYNQ notebook for the board |

## Python baseline

Create the environment once, from the repo root:

    python3 -m venv .venv
    source .venv/bin/activate        # Windows: .venv\Scripts\activate
    pip install -r requirements.txt

Then, with the environment activated:

    python baseline/run_baseline.py   # plots the map and times the CAF from 8x8 to 256x256 bins
    python -m pytest tests            # tests

`run_baseline.py` saves `range_doppler_map.png` and `range_doppler_map_cuts.png`.
Use `--no-plot` to only run the benchmark, or `--output <name>.png` to rename the plots.

## HLS designs

Needs Vitis HLS 2025.1. Each design runs C simulation, C synthesis, and C/RTL
co-simulation for the xc7z020 at 100 MHz. To run one design, from its folder:

    cd hls/opt2_fixed_point
    vitis-run --mode hls --tcl run_hls.tcl

To run several and compare them, from `hls/`:

    ./run_all.sh                      # all four designs, 8 Doppler bins
    ./run_all.sh opt2_fixed_point     # only the folders named
    python3 compare_results.py        # cycles, speedup, and resources of every design run so far

Options, set as environment variables:

| Variable | Default | Effect |
| --- | --- | --- |
| `CAF_FREQ_BINS` | 8 | Number of Doppler bins (the board design is always 256) |
| `CAF_LANES` | 8 | Bins computed in parallel (opt3 and board); the bins must be a multiple of it |
| `CAF_SKIP_COSIM` | unset | Set to 1 to skip co-simulation (board only) |

For example, the full 256 x 256 map with 16 lanes:

    CAF_FREQ_BINS=256 CAF_LANES=16 ./run_all.sh opt3_parallel_bins

Each size gets its own project folder (`caf_<n>bins.proj`, or
`caf_<n>bins_<m>lanes.proj` for opt3), so runs do not overwrite each other.
Co-simulating `baseline` or `opt1_butterflies` with 256 bins takes hours, so
name the folders you want when using large sizes.

Read latency from co-simulation (`<project>/solution/sim/report/cross_ambiguity_cosim.rpt`),
not from the synthesis report, which gives a worst case. `compare_results.py`
does this.

The baseline's testbench also builds without Vitis:

    cd hls/baseline
    g++ -o caf_test caf.cpp fft.cpp caf_test.cpp && ./caf_test

## Board (PYNQ-Z2)

Build the IP and the bitstream (Vitis HLS and Vivado 2025.1):

    cd hls/board && vitis-run --mode hls --tcl run_hls.tcl
    cd ../../vivado && vivado -mode batch -source build.tcl

This writes `board/caf.bit` and `board/caf.hwh`, plus timing and utilization
reports in `vivado/reports/`.

To run on the board, copy `board/` (`caf.bit`, `caf.hwh`, `caf_host.ipynb`)
and `baseline/` into one folder on the board, for example under
`/home/xilinx/jupyter_notebooks/`. Then open `caf_host.ipynb` in Jupyter and
run all cells. The notebook:

1. programs the FPGA,
2. runs the 256 x 256 CAF on the FPGA and checks every value against the Python CAF,
3. times the FPGA (start to done, and end to end) and the Python CAF on the ARM,
4. plots both range-Doppler maps.

A run of the notebook with its outputs is saved in `board_results/`.
