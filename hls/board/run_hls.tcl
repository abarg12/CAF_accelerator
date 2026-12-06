# Vitis HLS script for the board version of the CAF (opt3 with AXI
# interfaces), for the PYNQ-Z2.
#
#   vitis-run --mode hls --tcl run_hls.tcl
#
# Runs C simulation, C synthesis, C/RTL co-simulation, and exports the IP for
# Vivado (../../vivado/build.tcl). Unlike the other designs, the default is the
# full 256 x 256 map, since this is the one that goes on the board. Set
# CAF_LANES (default 8) to change how many bins are computed at once, and
# CAF_SKIP_COSIM=1 to skip co-simulation. The project is caf_board.proj.

set freq_bins 256
set lanes 8
if {[info exists ::env(CAF_LANES)]} {
	set lanes $::env(CAF_LANES)
}
set cflags "-DNUM_OF_FREQ_BINS=$freq_bins -DNUM_OF_LANES=$lanes"

open_project caf_board.proj -reset
add_files caf.cpp -cflags $cflags
add_files fft.cpp -cflags $cflags
add_files -tb caf_test.cpp -cflags $cflags
set_top cross_ambiguity

open_solution solution -reset

# PYNQ-Z2 (Zynq-7020), 100 MHz clock
set_part xc7z020clg400-1
create_clock -period 10

# The Zynq-7000 has 32 bit addresses, so the buffer addresses are one register
# each
config_interface -m_axi_addr64=false

csim_design
csynth_design
if {!([info exists ::env(CAF_SKIP_COSIM)] && $::env(CAF_SKIP_COSIM))} {
	cosim_design -O
}

# IP for Vivado, in caf_board.proj/solution/impl/ip
export_design -format ip_catalog

exit
