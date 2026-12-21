# Runs the serial program several times on each grid and saves every time in timings.csv.
# One extra warm-up run is done first and not counted. Close other programs before running it.
# Run: python measure.py
import csv
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "03_Serial_Baseline")
LARGE = os.path.join(HERE, "..", "..", "Phase1_large_data")
PROGRAM = os.path.join(BASE, "serial.exe" if os.name == "nt" else "serial")
PARTS = ["Read input", "Stencil", "Statistics", "Write results", "Total"]

CASES = [                                     # name, input folder, members, counted runs
    ("64x64", os.path.join(BASE, "SmogCast_Dataset"), 16, 10),
    ("S", os.path.join(LARGE, "SmogCast_Dataset_S"), 1, 10),
    ("M", os.path.join(LARGE, "SmogCast_Dataset_M"), 1, 5),
]

with open(os.path.join(HERE, "timings.csv"), "w", newline="") as f, tempfile.TemporaryDirectory() as out:
    writer = csv.writer(f)
    writer.writerow(["grid", "members", "run"] + PARTS)
    for name, folder, members, runs in CASES:
        rows = []
        for run in range(runs + 1):
            text = subprocess.run([PROGRAM, str(members), folder, out], capture_output=True, text=True, check=True).stdout
            times = {line.split(":")[0].strip(): line.split(":")[1].split()[0] for line in text.splitlines() if ":" in line}
            if run > 0:                       # run 0 is the warm-up
                rows.append([float(times[p]) for p in PARTS])
                writer.writerow([name, members, run] + rows[-1])
        print(f"{name}, {members} member(s), {runs} runs")
        for q, part in enumerate(PARTS):
            values = [r[q] for r in rows]
            average = sum(values) / runs
            print(f"  {part:14s} average {average:8.4f} s   minimum {min(values):8.4f} s   maximum {max(values):8.4f} s   {100 * average / (sum(r[-1] for r in rows) / runs):5.1f} %")
