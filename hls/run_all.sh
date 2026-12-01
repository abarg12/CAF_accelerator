#!/bin/sh
# Run Vitis HLS on the three optimizations, one after another, and print the
# results side by side.
#
#   ./run_all.sh                      all three
#   ./run_all.sh opt3_parallel_bins   only the folders named
#
# CAF_FREQ_BINS (default 8) and CAF_LANES (default 8, opt3 only) are passed on.

cd "$(dirname "$0")" || exit 1
[ $# -eq 0 ] && set -- opt1_butterflies opt2_fixed_point opt3_parallel_bins
failed=""
for design in "$@"; do
	echo "=== $design ==="
	(cd "$design" && vitis-run --mode hls --tcl run_hls.tcl) || failed="$failed $design"
done
python3 compare_results.py
[ -z "$failed" ] || { echo "FAILED:$failed"; exit 1; }
