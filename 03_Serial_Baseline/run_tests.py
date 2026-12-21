# Small tests with answers that can be worked out by hand.
# Each test makes a tiny dataset (8 x 8 cells, 2 hours), runs the serial program and checks the final grid.
# Run: python run_tests.py
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAM = os.path.join(HERE, "serial.exe" if os.name == "nt" else "serial")
N, HOURS, STEPS = 8, 2, 14
DT = 3600 / STEPS
TOTAL_STEPS = HOURS * STEPS


def run(start=lambda i, j: 80, u=0, v=0, emission=0, K=0, decay=0):
    with tempfile.TemporaryDirectory() as folder:
        def write(name, header, rows):
            with open(os.path.join(folder, name), "w") as f:
                f.write(header + "\n")
                for r in rows:
                    f.write(",".join(map(str, r)) + "\n")
        cells = [(i, j) for i in range(N) for j in range(N)]
        write("initial_conditions.csv", "row,col,pm", [(i, j, start(i, j)) for i, j in cells])
        write("cells_static.csv", "row,col,district,population", [(i, j, 0, 1) for i, j in cells])
        write("hourly_forcing.csv", "header",
              [(h, i, j, emission, u, v, 20, 50) for h in range(HOURS) for i, j in cells])
        write("wind_members.csv", "header", [(0, h, 0, 0) for h in range(HOURS)])
        with open(os.path.join(folder, "config.txt"), "w") as f:
            f.write(f"rows={N}\ncols={N}\nhours={HOURS}\nmembers=1\ncell_size_m=1875\nsteps_per_hour={STEPS}\n"
                    f"diffusion_K_m2_s={K}\ndecay_lambda_per_s={decay}\nthreshold_1_ug_m3=150\n"
                    "threshold_2_ug_m3=250\neast_inflow_ug_m3=100\n")
        result = subprocess.run([PROGRAM, "1", folder, os.path.join(folder, "out")], capture_output=True, text=True)
        if result.returncode != 0:
            sys.exit("serial program failed: " + result.stderr)
        with open(os.path.join(folder, "out", "final_field.csv")) as f:
            return [[float(x) for x in line.split(",")] for line in f]


def spot(i, j):                      # one polluted cell in the middle
    return 1000 if (i, j) == (4, 4) else 0


failed = 0


def report(name, passed, detail):
    global failed
    failed += not passed
    print(f"{'PASS' if passed else 'FAIL'}  {name:44s} {detail}")


def error(grid, expected):
    return max(abs(x - expected) for row in grid for x in row)


e = error(run(u=2, v=1, K=50), 80)
report("1. Same value everywhere: wind changes nothing", e < 1e-9, f"error {e:.2g}")

expected = 80 * (1 - 0.00002 * DT) ** TOTAL_STEPS
e = error(run(decay=0.00002), expected)
report("2. Decay only: C0 * (1 - lambda*dt)^n", e < 1e-9, f"80 -> {expected:.4f}, error {e:.2g}")

e = error(run(emission=5), 80 + 5 * HOURS)
report("3. Emission 5 per hour for 2 hours: +10", e < 1e-9, f"80 -> 90, error {e:.2g}")

g = run(start=spot, K=1000)
total = sum(map(sum, g))
report("4. Diffusion: smog spreads, total is the same", abs(total - 1000) < 1e-9 and 0 < g[4][3] < g[4][4] < 1000,
       f"total {total:.6f}, middle cell 1000 -> {g[4][4]:.1f}")

g = run(start=spot, u=0.5)
report("5. Wind to the east: smog moves east only", g[4][5] > 0 and g[4][3] == 0 and g[5][4] == 0 and g[3][4] == 0,
       f"east neighbour {g[4][5]:.1f}, west neighbour {g[4][3]:.1f}")

g = run(start=spot, v=0.5)
report("6. Wind to the north: smog moves north only", g[5][4] > 0 and g[3][4] == 0 and g[4][5] == 0 and g[4][3] == 0,
       f"north neighbour {g[5][4]:.1f}, south neighbour {g[3][4]:.1f}")

g_in, g_out = run(start=lambda i, j: 10, u=-1), run(start=lambda i, j: 10, u=1)
report("7. East inflow only when wind comes from east", g_in[4][7] > g_in[4][0] >= 10 and g_in[4][7] > 50 and error(g_out, 10) == 0,
       f"east edge 10 -> {g_in[4][7]:.1f} (u=-1), no change (u=+1)")

print("ALL TESTS PASSED" if not failed else f"{failed} TEST(S) FAILED")
sys.exit(1 if failed else 0)
