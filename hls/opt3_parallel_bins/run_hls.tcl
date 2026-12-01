# Vitis HLS script for optimization 3: several Doppler bins in parallel.
#
#   vitis-run --mode hls --tcl run_hls.tcl
#
# Runs C simulation, C synthesis, and C/RTL co-simulation. The design is built
# with 8 Doppler bins so that co-simulation is quick. Set CAF_FREQ_BINS to
# build a different size and CAF_LANES (default 8) to change how many bins are
# computed at once; the bins must be a multiple of the lanes. Each combination
# gets its own project, caf_<n>bins_<m>lanes.proj, so running one does not
# erase the results of another.

set freq_bins 8
if {[info exists ::env(CAF_FREQ_BINS)]} {
	set freq_bins $::env(CAF_FREQ_BINS)
}
set lanes 8
if {[info exists ::env(CAF_LANES)]} {
	set lanes $::env(CAF_LANES)
}
set cflags "-DNUM_OF_FREQ_BINS=$freq_bins -DNUM_OF_LANES=$lanes"

open_project caf_${freq_bins}bins_${lanes}lanes.proj -reset
add_files caf.cpp -cflags $cflags
add_files fft.cpp -cflags $cflags
add_files -tb caf_test.cpp -cflags $cflags
set_top cross_ambiguity

open_solution solution -reset

# PYNQ-Z2 (Zynq-7020), 100 MHz clock
set_part xc7z020clg400-1
create_clock -period 10

csim_design
csynth_design
cosim_design -O

exit
