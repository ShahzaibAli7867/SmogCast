# Solves the same model separately in NumPy and compares it with the output of serial.cpp.
# Run: python verify.py [input folder] [output folder]
import sys
import numpy as np

inp = sys.argv[1] if len(sys.argv) > 1 else "SmogCast_Dataset"
out = sys.argv[2] if len(sys.argv) > 2 else "sample_output"
LIMIT = 1e-6   # largest allowed difference in ug/m3


def load(folder, name):
    return np.loadtxt(f"{folder}/{name}", delimiter=",", skiprows=1, ndmin=2)


cfg = {k: float(v) for k, v in (line.split("=") for line in open(f"{inp}/config.txt") if "=" in line)}
R, C, H = int(cfg["rows"]), int(cfg["cols"]), int(cfg["hours"])
dx, K, lam = cfg["cell_size_m"], cfg["diffusion_K_m2_s"], cfg["decay_lambda_per_s"]
steps = int(cfg["steps_per_hour"])
dt = 3600 / steps

start = load(inp, "initial_conditions.csv")[:, 2].reshape(R, C)
static = load(inp, "cells_static.csv")
district, people = static[:, 2].astype(int), static[:, 3]
hourly = load(inp, "hourly_forcing.csv").reshape(H, R, C, 8)
change = load(inp, "wind_members.csv").reshape(int(cfg["members"]), H, 4)

got_d, got_s = load(out, "district_hourly.csv"), load(out, "summary_hourly.csv")
got_h, got_p = load(out, "hotspots_hourly.csv"), load(out, "probability_map_1km.csv")
M = int(got_s[:, 0].max()) + 1
ids = np.unique(district)
top = min(20, R * C)

# all members are solved together: pm has the shape (member, row, col)
pm = np.repeat(start[None], M, axis=0)
peak = np.zeros_like(pm)
want_d, want_s, want_h = np.zeros((M, H, len(ids), 2)), np.zeros((M, H, 3)), np.zeros((M, H, top))
for h in range(H):
    u = hourly[h, :, :, 4] + change[:M, h, 2, None, None]
    v = hourly[h, :, :, 5] + change[:M, h, 3, None, None]
    source = hourly[h, :, :, 3] / 3600
    for _ in range(steps):
        west = np.concatenate([pm[:, :, :1], pm[:, :, :-1]], axis=2)
        inflow = np.where(u[:, :, -1:] < 0, cfg["east_inflow_ug_m3"], pm[:, :, -1:])
        east = np.concatenate([pm[:, :, 1:], inflow], axis=2)
        south = np.concatenate([pm[:, :1], pm[:, :-1]], axis=1)
        north = np.concatenate([pm[:, 1:], pm[:, -1:]], axis=1)
        advection = (np.maximum(u, 0) * (pm - west) + np.minimum(u, 0) * (east - pm)
                     + np.maximum(v, 0) * (pm - south) + np.minimum(v, 0) * (north - pm)) / dx
        pm = pm + dt * (K * (east + west + north + south - 4 * pm) / dx**2 - advection - lam * pm + source)
    peak = np.maximum(peak, pm)
    flat = pm.reshape(M, -1)
    for q, d in enumerate(ids):
        want_d[:, h, q, 0] = flat[:, district == d].mean(axis=1)
        want_d[:, h, q, 1] = flat[:, district == d].max(axis=1)
    want_s[:, h, 0] = flat @ people / people.sum()
    want_s[:, h, 1] = (flat > cfg["threshold_1_ug_m3"]).sum(axis=1)
    want_s[:, h, 2] = (flat > cfg["threshold_2_ug_m3"]).sum(axis=1)
    want_h[:, h] = -np.sort(-flat, axis=1)[:, :top]
    if h == H - 1:
        final0 = pm[0]

# 1 km map: a block uses the highest cell that it touches
mr, mc = round(R * dx / 1000), round(C * dx / 1000)
want_p = np.zeros((mr * mc, 2))
for a in range(mr):
    rr = [i for i in range(R) if i * dx < (a + 1) * 1000 and (i + 1) * dx > a * 1000]
    for b in range(mc):
        cc = [j for j in range(C) if j * dx < (b + 1) * 1000 and (j + 1) * dx > b * 1000]
        block = peak[:, rr[0]:rr[-1] + 1, cc[0]:cc[-1] + 1].max(axis=(1, 2))
        want_p[a * mc + b] = [(block > cfg["threshold_1_ug_m3"]).mean(), (block > cfg["threshold_2_ug_m3"]).mean()]

final = np.loadtxt(f"{out}/final_field.csv", delimiter=",", ndmin=2)
checks = [
    ("final grid (member 0)", final, final0, LIMIT),
    ("district means", got_d[:, 3], want_d[..., 0].ravel(), LIMIT),
    ("district maxima", got_d[:, 4], want_d[..., 1].ravel(), LIMIT),
    ("population exposure", got_s[:, 2], want_s[..., 0].ravel(), LIMIT),
    ("cells above limit 1", got_s[:, 3], want_s[..., 1].ravel(), 0),
    ("cells above limit 2", got_s[:, 4], want_s[..., 2].ravel(), 0),
    ("top-20 values", got_h[:, 5], want_h.ravel(), LIMIT),
    ("1 km probability map", got_p[:, 2:], want_p, 1e-5),   # file has 6 digits
]
ok = True
for name, got, want, allowed in checks:
    diff = np.abs(got - want).max() if got.shape == want.shape else float("inf")
    ok = ok and diff <= allowed
    print(f"{'PASS' if diff <= allowed else 'FAIL'}  {name:24s} largest difference = {diff:.3g}")
print(f"{M} member(s), PM2.5 range at hour ends: {got_d[:, 3].min():.1f} (lowest district mean) to {got_d[:, 4].max():.1f}")
print(f"Highest share of members above limit 1: {got_p[:, 2].max():.2f}, limit 2: {got_p[:, 3].max():.2f}")
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
