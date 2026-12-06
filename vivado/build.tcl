# Vivado script: Zynq PS + the CAF IP at 100 MHz, for the PYNQ-Z2.
#
#   cd vivado && vivado -mode batch -source build.tcl
#
# Run hls/board/run_hls.tcl first: it exports the IP this script uses.
# Writes ../board/caf.bit and ../board/caf.hwh (same base name, same build,
# as PYNQ needs) and post-implementation reports in ./reports/.

set PART    xc7z020clg400-1                                              ;# PYNQ-Z2
set IP_REPO [file normalize ../hls/board/caf_board.proj/solution/impl/ip]
set PROJ    caf_vivado
set BD      design_1

create_project $PROJ ./$PROJ -part $PART -force
set_property ip_repo_paths $IP_REPO [current_project]
update_ip_catalog

create_bd_design $BD

# Zynq PS with a 100 MHz PL clock, GP0 for the control registers, and HP0 for
# the IP's DDR accesses
set ps [create_bd_cell -type ip -vlnv xilinx.com:ip:processing_system7 ps7]
apply_bd_automation -rule xilinx.com:bd_rule:processing_system7 \
    -config {make_external "FIXED_IO, DDR" Master "Disable" Slave "Disable"} $ps
set_property -dict [list \
    CONFIG.PCW_FPGA0_PERIPHERAL_FREQMHZ {100} \
    CONFIG.PCW_USE_M_AXI_GP0 {1} \
    CONFIG.PCW_USE_S_AXI_HP0 {1}] $ps

# The CAF IP (HLS top function cross_ambiguity)
set caf_def [lindex [get_ipdefs -filter {NAME == cross_ambiguity}] 0]
if {$caf_def eq ""} {
    puts "ERROR: no cross_ambiguity IP in $IP_REPO, run hls/board/run_hls.tcl first"
    exit 1
}
create_bd_cell -type ip -vlnv $caf_def caf_0

# Control: PS GP0 -> s_axi_control (start/done, buffer addresses, doppler_step)
apply_bd_automation -rule xilinx.com:bd_rule:axi4 \
    -config {Clk_master {Auto} Clk_slave {Auto} Clk_xbar {Auto} Master {/ps7/M_AXI_GP0} Slave {/caf_0/s_axi_control} ddr_seg {Auto} intc_ip {New AXI Interconnect} master_apm {0}} \
    [get_bd_intf_pins caf_0/s_axi_control]

# Data: m_axi_gmem -> PS HP0 (DDR)
apply_bd_automation -rule xilinx.com:bd_rule:axi4 \
    -config {Clk_master {Auto} Clk_slave {Auto} Clk_xbar {Auto} Master {/caf_0/m_axi_gmem} Slave {/ps7/S_AXI_HP0} ddr_seg {Auto} intc_ip {Auto} master_apm {0}} \
    [get_bd_intf_pins ps7/S_AXI_HP0]

assign_bd_address
validate_bd_design
save_bd_design

add_files -norecurse [make_wrapper -files [get_files $BD.bd] -top]
set_property top ${BD}_wrapper [current_fileset]

launch_runs impl_1 -to_step write_bitstream -jobs 4
wait_on_run impl_1
if {[get_property PROGRESS [get_runs impl_1]] ne "100%"} {
    puts "ERROR: implementation did not finish, see ./$PROJ/$PROJ.runs/impl_1/runme.log"
    exit 1
}

open_run impl_1
file mkdir reports
report_utilization               -file reports/utilization.rpt
report_utilization -hierarchical -file reports/utilization_hier.rpt
report_timing_summary            -file reports/timing_summary.rpt

file mkdir ../board
file copy -force [lindex [glob ./$PROJ/$PROJ.runs/impl_1/*.bit] 0] ../board/caf.bit
file copy -force [lindex [glob ./$PROJ/$PROJ.gen/sources_1/bd/$BD/hw_handoff/*.hwh] 0] ../board/caf.hwh
puts "Done: ../board/caf.bit and ../board/caf.hwh, reports in ./reports/"
exit
