# SmogCast: serial baseline (CC425 PDC, Phase 1)

A serial C++ program that forecasts PM2.5 for 48 hours over a 120 km x 120 km region around Lahore. Its output is the reference for the OpenMP, MPI and CUDA versions in Phase 2.

Team (Section V-11): Ayeza Khan, Haleema Sadia Amjad, Shahzaib Ali, Ahsan Majeed

## Build and run

Needs a C++17 compiler. Tested with g++ (WinLibs) on Windows 10.

    cd 03_Serial_Baseline
    g++ -O2 serial.cpp -o serial
    ./serial

This runs 16 wind members on the 64 x 64 dataset and writes to `sample_output`. Other runs: `./serial [members] [input folder] [output folder]`, with 1 to 32 members.

The larger grids of the project brief, S (120 x 120) and M (480 x 480), are made with:

    python generate_tier.py S ../../Phase1_large_data
    python generate_tier.py M ../../Phase1_large_data
    ./serial 1 ../../Phase1_large_data/SmogCast_Dataset_M sample_output_M

Grid M needs about 450 MB, so it is not included. S and M are set up for 1 member (the unchanged wind). For 16 members change `steps_per_hour` in their `config.txt` to 27 (S) or 115 (M); the program stops if the time step is too large.

## Input

`SmogCast_Dataset` holds synthetic data (seed 42), not real measurements. `Dataset_README.md` explains each file, how to generate it and our assumptions.

## Model

`C_new = C + dt * (K * (E + W + N + S - 4C) / dx^2 - advection - lambda * C + emission)`

- Advection is first-order upwind.
- East boundary: smog enters when u < 0. All other boundaries copy the edge cell.
- Wind and emission change every hour. There are 14 time steps per hour.
- The program stops if the time step is above the stability limit in the project brief.

## Output (`sample_output`)

| File | Content |
|---|---|
| `district_hourly.csv` | Mean and maximum PM2.5 of each district |
| `summary_hourly.csv` | Population-weighted exposure, cells above 150 and 250 ug/m3 |
| `hotspots_hourly.csv` | The 20 most polluted cells |
| `probability_map_1km.csv` | Share of members above each limit at the end of any hour |
| `final_field.csv` | Full-precision final grid of member 0, the reference for Phase 2 |
| `run_log.txt` | Screen output of the run |

The first three files have one set of rows for each member and hour. A 1 km block uses the highest cell that it touches.

## Correctness checks

    python verify.py       (needs numpy)
    python run_tests.py

- `verify.py` solves the same model separately in NumPy and compares every output. The limit is 0.000001 ug/m3. All checks pass; the largest difference in the final grid is 1.4e-14.
- `run_tests.py` runs 7 small cases with known answers (for example decay only). All pass.

Both the 64 x 64 grid and the S and M grids pass `verify.py`. The results are saved in `test_evidence`. No reference output was supplied, so these checks show that the model is computed correctly, not that the forecast matches real air quality.

## Known limitations

- PM2.5 stays below 138 ug/m3 on all three grids, so the 150 and 250 limits are never crossed and every probability is 0. The limit code was also checked with limits of 50 and 80 (`test_evidence/verify_low_limits.txt`).
- A cell is 1.875 km wide, so the 1 km map has no more detail than the 64 x 64 grid.

## Performance

`04_Baseline_Performance.pdf` has the results. `04_Measurements` has the scripts and raw data: `python measure.py` repeats the timing, `memory_test.cpp` measures the memory speed.

## AI assistance

Claude (Anthropic) was used to review the design documents and to write `serial.cpp`, `verify.py`, `run_tests.py`, `generate_extra_inputs.py`, `generate_tier.py`, the measurement scripts, the performance report and the README files.
