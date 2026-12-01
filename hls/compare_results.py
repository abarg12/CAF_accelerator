"""Print the results of every HLS design next to each other.

    python3 compare_results.py

Reads the Vitis reports in <design>/*.proj/solution. Only results that exist
are shown: a "-" means that step has not been run or its report was not copied
here. Cycles are measured by C/RTL co-simulation. The latency in the synthesis
report is not used, because it is a worst case.
"""

import re
from pathlib import Path

CLOCK_NS = 10
NUM_OF_SAMPLES = 256
HERE = Path(__file__).resolve().parent


def read(path):
    return path.read_text(errors="replace") if path.is_file() else ""


def design_results(project):
    solution = project / "solution"
    synthesis = read(solution / "syn/report/csynth.rpt")
    simulation = read(solution / "sim/report/cross_ambiguity_cosim.rpt")
    c_simulation = read(solution / "csim/report/cross_ambiguity_csim.log")

    result = {"name": f"{project.parent.name}/{project.stem}"}
    # The output map has one address per range-Doppler bin
    port = re.search(r"range_doppler_map_address0\s*\|\s*out\s*\|\s*(\d+)", synthesis)
    result["bins"] = 2 ** int(port.group(1)) // NUM_OF_SAMPLES if port else None
    top = re.search(r"^\s*\|\s*\+ cross_ambiguity\*?\s.*$", synthesis, re.M)
    if top:
        cells = [cell.strip() for cell in top.group(0).strip().strip("|").split("|")]
        # ..., BRAM, DSP, FF, LUT, URAM
        result["bram"], result["dsp"], result["ff"], result["lut"] = cells[-5:-1]
    error = re.search(r"Largest difference from the reference CAF: (\S+)", c_simulation)
    result["error"] = error.group(1) if error else None
    passed = re.search(r"Verilog\|\s*(\w+)\|\s*(\d+)\|\s*(\d+)\|\s*(\d+)\|", simulation)
    if passed and passed.group(1) == "Pass":
        result["cycles"] = int(passed.group(4))
    elif passed or re.search(r"Verilog\|\s*Fail", simulation):
        result["cosim_failed"] = True
    return result


def main():
    results = [design_results(p) for p in sorted(HERE.glob("*/*.proj"))]
    results = [r for r in results if len([v for v in r.values() if v]) > 1]
    if not results:
        print("No results found. Run ./run_all.sh first.")
        return
    # Baseline cycles for each number of Doppler bins, for the speedup column
    baseline = {r["bins"]: r["cycles"] for r in results
                if r["name"].startswith("baseline") and "cycles" in r}

    header = ["design", "bins", "cosim cycles", "time (ms)", "cycles/bin", "speedup",
              "DSP", "LUT", "FF", "BRAM", "C sim error"]
    rows = []
    for r in results:
        cycles, bins = r.get("cycles"), r["bins"]
        rows.append([
            r["name"], str(bins or "-"),
            f"{cycles:,}" if cycles else "FAILED" if r.get("cosim_failed") else "-",
            f"{cycles * CLOCK_NS / 1e6:.3f}" if cycles else "-",
            f"{cycles / bins:,.0f}" if cycles and bins else "-",
            f"{baseline[bins] / cycles:.1f}x" if cycles and bins in baseline else "-",
            r.get("dsp", "-"), r.get("lut", "-"), r.get("ff", "-"), r.get("bram", "-"),
            r["error"] or "-",
        ])
    widths = [max(len(row[i]) for row in [header] + rows) for i in range(len(header))]
    for row in [header] + rows:
        print("  ".join(cell.ljust(w) if i == 0 else cell.rjust(w)
                        for i, (cell, w) in enumerate(zip(row, widths))))
    print(f"\nTimes are at {1000 / CLOCK_NS:.0f} MHz. Compare only rows with the same number of bins.")
    if not baseline:
        print("No speedups: there is no baseline co-simulation report.")


if __name__ == "__main__":
    main()
