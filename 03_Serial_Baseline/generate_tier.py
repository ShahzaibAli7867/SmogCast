# Makes the same kind of dataset on the project's larger grids: S = 120 x 120, M = 480 x 480.
# Uses the formulas of generate_smogcast_dataset.py. Its hotspot positions are written in cells of the
# 64 x 64 grid, so they are scaled here and every grid shows the same 120 km x 120 km region.
#
# Run: python generate_tier.py S ../../Phase1_large_data
#      (tier, folder for the result; tier M needs about 450 MB)
import math
import os
import random
import shutil
import sys
from multiprocessing import Pool

HOURS, SEED = 48, 42
TIERS = {"S": (120, 25), "M": (480, 109)}      # cells per side, time steps per hour (from the brief)
HERE = os.path.dirname(os.path.abspath(__file__))

# id, km east, km north, city population, city spread (km): same as generate_extra_inputs.py
DISTRICTS = [(0, 0, 0, 13000000, 9), (1, -34, 18, 600000, 4), (2, 10, -48, 500000, 4),
             (3, -55, -10, 150000, 4), (4, -14, 55, 2500000, 4), (5, 45, 50, 150000, 4),
             (6, 50, 5, 1300000, 4), (7, -40, -45, 300000, 4), (8, 45, -40, 300000, 4)]


def gaussian(x, y, cx, cy, spread):
    return math.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2 * spread ** 2))


def position(i, n):                             # cell i of n -> position on the 64 x 64 grid
    return (i + 0.5) * 64 / n - 0.5


def write_hour(job):                            # one hour of hourly_forcing.csv
    hour, n, path = job
    rng = random.Random(SEED * 1000 + hour)
    pos = [position(i, n) for i in range(n)]
    traffic = 0.5 + 0.8 * math.exp(-((hour - 8) ** 2) / 12) + 0.9 * math.exp(-((hour - 18) ** 2) / 15)
    temperature = 27 + 7 * math.sin(2 * math.pi * (hour - 8) / 24)
    humidity = 60 - 15 * math.sin(2 * math.pi * (hour - 8) / 24)
    end = f",{temperature:.2f},{humidity:.2f}\n"
    u0, v0 = 2.5 + 0.5 * math.sin(hour / 6), 1.0 + 0.4 * math.cos(hour / 8)
    add_v = [0.2 * math.cos(y / 10) for y in pos]
    with open(path, "w", newline="") as f:
        for i, x in enumerate(pos):
            add_u = 0.2 * math.sin(x / 10)
            row = []
            for j, y in enumerate(pos):
                e = 2 + 8 * gaussian(x, y, 15, 18, 8) + 7 * gaussian(x, y, 45, 20, 10) + 9 * gaussian(x, y, 30, 48, 9)
                e = e * traffic + rng.uniform(0, 0.5)
                u = u0 + add_u + rng.uniform(-0.2, 0.2)
                v = v0 + add_v[j] + rng.uniform(-0.2, 0.2)
                row.append(f"{hour},{i},{j},{e:.3f},{u:.3f},{v:.3f}{end}")
            f.write("".join(row))


if __name__ == "__main__":
    tier, target = sys.argv[1], sys.argv[2]
    n, steps = TIERS[tier]
    folder = os.path.join(target, "SmogCast_Dataset_" + tier)
    os.makedirs(folder, exist_ok=True)
    km = 120 / n
    rng = random.Random(SEED)

    with open(os.path.join(folder, "initial_conditions.csv"), "w") as f:
        f.write("row,col,pm25_ug_m3\n")
        for i in range(n):
            for j in range(n):
                x, y = position(i, n), position(j, n)
                pm = 35 + 8 * math.sin(x / 10) + 6 * math.cos(y / 12)
                for cx, cy, strength, spread in [(15, 18, 90, 7), (45, 20, 75, 9), (30, 48, 110, 8), (52, 50, 65, 6)]:
                    pm += strength * gaussian(x, y, cx, cy, spread)
                f.write(f"{i},{j},{max(5.0, pm + rng.uniform(-2, 2)):.3f}\n")

    with open(os.path.join(folder, "cells_static.csv"), "w") as f:
        f.write("row,col,district_id,population\n")
        for i in range(n):
            for j in range(n):
                x, y = (j + 0.5) * km - 60, (i + 0.5) * km - 60
                nearest = min(DISTRICTS, key=lambda d: (x - d[1]) ** 2 + (y - d[2]) ** 2)[0]
                density = 400 + sum(d[3] / (2 * math.pi * d[4] ** 2) * gaussian(x, y, d[1], d[2], d[4]) for d in DISTRICTS)
                f.write(f"{i},{j},{nearest},{round(density * km ** 2)}\n")

    base = os.path.join(HERE, "SmogCast_Dataset")
    shutil.copy(os.path.join(base, "wind_members.csv"), folder)
    shutil.copy(os.path.join(base, "districts.csv"), folder)
    change = {"rows": n, "cols": n, "cell_size_m": 120000 // n, "steps_per_hour": steps}
    with open(os.path.join(base, "config.txt")) as old, open(os.path.join(folder, "config.txt"), "w") as new:
        for line in old:
            name = line.split("=")[0]
            new.write(f"{name}={change[name]}\n" if name in change else line)

    # the 48 hours are written by 4 processes and then joined in order
    parts = [os.path.join(folder, f"part_{h}.tmp") for h in range(HOURS)]
    with Pool(4) as pool:
        pool.map(write_hour, [(h, n, parts[h]) for h in range(HOURS)], chunksize=1)
    with open(os.path.join(folder, "hourly_forcing.csv"), "wb") as out:
        out.write(b"hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,temperature_c,relative_humidity_pct\n")
        for part in parts:
            with open(part, "rb") as f:
                shutil.copyfileobj(f, out)
            os.remove(part)
    print("Tier", tier, "written to", folder)
