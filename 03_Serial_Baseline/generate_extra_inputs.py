# Adds the inputs that generate_smogcast_dataset.py does not create:
# districts, population, wind members and model settings.
# Run it after generate_smogcast_dataset.py, in the same folder.
import csv
import math
import os
import random

ROWS = 64
COLS = 64
HOURS = 48
MEMBERS = 32          # the main run uses the first 16
SEED = 42
CELL_KM = 120 / 64    # 1.875 km
OUTPUT_DIR = "SmogCast_Dataset"

os.makedirs(OUTPUT_DIR, exist_ok=True)
rng = random.Random(SEED)

# id, name, km east of Lahore, km north of Lahore, city population, city spread (km)
# Positions and populations are rough values.
districts = [
    (0, "Lahore", 0, 0, 13000000, 9),
    (1, "Sheikhupura", -34, 18, 600000, 4),
    (2, "Kasur", 10, -48, 500000, 4),
    (3, "Nankana Sahib", -55, -10, 150000, 4),
    (4, "Gujranwala", -14, 55, 2500000, 4),
    (5, "Narowal", 45, 50, 150000, 4),
    (6, "Amritsar (India)", 50, 5, 1300000, 4),
    (7, "Okara-Pattoki", -40, -45, 300000, 4),
    (8, "Ferozepur-Tarn Taran (India)", 45, -40, 300000, 4),
]
RURAL_PER_KM2 = 400


def write_csv(name, header, rows):
    with open(os.path.join(OUTPUT_DIR, name), "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)


write_csv("districts.csv", ["district_id", "name"], [d[:2] for d in districts])

# One row per cell. Row 0 is the south edge, column 0 is the west edge.
cells = []
for i in range(ROWS):
    for j in range(COLS):
        x = (j + 0.5) * CELL_KM - 60
        y = (i + 0.5) * CELL_KM - 60
        # a cell belongs to the nearest district centre
        nearest = min(districts, key=lambda d: (x - d[2]) ** 2 + (y - d[3]) ** 2)
        density = RURAL_PER_KM2
        for d in districts:
            distance2 = (x - d[2]) ** 2 + (y - d[3]) ** 2
            density += d[4] / (2 * math.pi * d[5] ** 2) * math.exp(-distance2 / (2 * d[5] ** 2))
        cells.append([i, j, nearest[0], round(density * CELL_KM ** 2)])
write_csv("cells_static.csv", ["row", "col", "district_id", "population"], cells)


# Wind of member m = wind in hourly_forcing.csv + (du, dv) of that member and hour.
# Member 0 is the original wind. Changes are never larger than 0.6 m/s.
def limit(value):
    return max(-0.6, min(0.6, value))


wind = []
for m in range(MEMBERS):
    bias_u, bias_v = rng.gauss(0, 0.25), rng.gauss(0, 0.25)   # same for all hours
    change_u = change_v = 0.0                                 # drifts from hour to hour
    for hour in range(HOURS):
        change_u = 0.8 * change_u + rng.gauss(0, 0.1)
        change_v = 0.8 * change_v + rng.gauss(0, 0.1)
        if m == 0:
            du = dv = 0.0
        else:
            du, dv = limit(bias_u + change_u), limit(bias_v + change_v)
        wind.append([m, hour, round(du, 3), round(dv, 3)])
write_csv("wind_members.csv", ["member", "hour", "du_m_s", "dv_m_s"], wind)

settings = """rows=64
cols=64
hours=48
members=32
main_run_members=16
cell_size_m=1875
steps_per_hour=14
diffusion_K_m2_s=50
decay_lambda_per_s=0.00002
threshold_1_ug_m3=150
threshold_2_ug_m3=250
east_inflow_ug_m3=100
hour0_clock_hour=0
"""
with open(os.path.join(OUTPUT_DIR, "config.txt"), "w", newline="\n") as file:
    file.write(settings)

print("Added districts.csv, cells_static.csv, wind_members.csv and config.txt")