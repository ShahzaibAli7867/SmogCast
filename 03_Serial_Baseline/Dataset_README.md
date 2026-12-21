# SmogCast dataset (64 x 64, 48 hours, seed 42)

Synthetic data, not real measurements. To make it again, run in this order (Python 3, no packages needed):

    python generate_smogcast_dataset.py
    python generate_extra_inputs.py

| File in SmogCast_Dataset | Content | Made by |
|---|---|---|
| initial_conditions.csv | Starting PM2.5 of each cell | dataset guide's generator |
| hourly_forcing.csv | Emission, wind, temperature and humidity per hour and cell | dataset guide's generator |
| metadata.json | Grid size, units, seed | dataset guide's generator |
| cells_static.csv | District and population of each cell | our addition |
| districts.csv | District names | our addition |
| wind_members.csv | Wind change (du, dv) of 32 members for each hour; member 0 has no change | our addition |
| config.txt | Model settings | our addition |

## Assumptions in our additions
- The grid covers 120 km x 120 km, so a cell is 1.875 km wide. Row 0 is south, column 0 is west.
- A cell belongs to the nearest district centre. Centres and populations are rough values, not official data.
- Wind of a member = wind in hourly_forcing.csv + (du, dv). Changes are at most 0.6 m/s.
- Decay (0.00002 per second) and east inflow (100 ug/m3, used only when u < 0) are our values. K = 50 m2/s is from the project brief.
- The time step is 3600 / 14 = 257.14 s, below the limit in the brief (276 s).
- Hour 0 is midnight, because the generator's traffic peaks are at hours 8 and 18.
- Emission is per hour, so divide it by 3600 before using it with a time step in seconds.

AI assistance: Claude (Anthropic) wrote generate_extra_inputs.py and this README.