#!/bin/sh
# Run Vitis HLS on the three optimizations and the baseline, one after another,
# and print the results side by side. The baseline runs last, because its
# co-simulation takes by far the longest.
#
#   ./run_all.sh                      all four
#   ./run_all.sh opt3_parallel_bins   only the folders named
#
# CAF_FREQ_BINS (default 8) and CAF_LANES (default 8, opt3 only) are passed on.
# For large sizes name the folders to run: co-simulating the baseline or opt1
# with 256 bins takes hours.

cd "$(dirname "$0")" || exit 1
[ $# -eq 0 ] && set -- opt1_butterflies opt2_fixed_point opt3_parallel_bins baseline
failed=""
for design in "$@"; do
	echo "=== $design ==="
	(cd "$design" && vitis-run --mode hls --tcl run_hls.tcl) || failed="$failed $design"
done
python3 compare_results.py
[ -z "$failed" ] || { echo "FAILED:$failed"; exit 1; }
