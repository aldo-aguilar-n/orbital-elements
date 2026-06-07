# Orbital Elements

Poetry-managed Python CLI tool that fetches TLEs for a NORAD catalog ID and writes a CSV with one row per TLE. The output includes the TLE epoch, TLE/SGP4 mean orbital elements, and useful derived quantities such as period, semi-major axis, perigee/apogee altitude, simple J2-based precession-rate estimates, beta angle, and estimated eclipse duration.

## Project layout

```text
orbital-elements/
├── pyproject.toml
├── LICENSE
├── README.md
├── .env.example
└── orbital_elements/
    ├── __init__.py
    ├── __main__.py
    └── main.py
```

## Install with Poetry

From the project directory:

```bash
poetry install
```

## Create the `.env` file

Historical closest-epoch TLE selection requires Space-Track GP_History access. Create a file named `.env` in the project directory:

```bash
cp .env.example .env
```

Then edit `.env` so it contains your Space-Track credentials:

```text
SPACE_TRACK_IDENTITY=your@email.com
SPACE_TRACK_PASSWORD=your_space_track_password
```

The app intentionally reads credentials from the project-local `.env` file.

## Run

Main usage:

Fetch all available historical TLEs from Space-Track:

```bash
poetry run orbital-elements --norad 68635
```

Fetch TLEs within a time range:

```bash
poetry run orbital-elements --norad 68635 --start 2026-05-01 --stop 2026-06-01
```

Write to a specific output file:

```bash
poetry run orbital-elements --norad 68635 --output canvas_elements.csv
```

Generate plots of selected orbital elements versus time:

```bash
poetry run orbital-elements --norad 68635 --start 2026-05-01 --stop 2026-06-01 --plot
```

Write plots to a specific directory:

```bash
poetry run orbital-elements --norad 68635 --plot --plot-dir canvas_plots
```

Use the latest CelesTrak TLE only when Space-Track credentials are unavailable:

```bash
poetry run orbital-elements --norad 25544 --use-celestrack
```

## Output columns

The CSV includes:

- `epoch`: TLE epoch in UTC.
- `inclination_deg`: TLE mean inclination.
- `raan_deg`: TLE mean right ascension of the ascending node.
- `eccentricity`: TLE mean eccentricity.
- `argp_deg`: TLE mean argument of perigee.
- `mean_anomaly_deg`: TLE mean anomaly.
- `mean_motion_rev_day`: TLE mean motion in revolutions per day.
- `period_min`: Orbital period derived from mean motion.
- `semi_major_axis_km`: Semi-major axis derived from mean motion.
- `perigee_altitude_km`: Perigee altitude above the reference Earth radius.
- `apogee_altitude_km`: Apogee altitude above the reference Earth radius.
- `raan_precession_deg_day`: Approximate J2 nodal precession rate.
- `argp_precession_deg_day`: Approximate J2 argument-of-perigee precession rate.
- `beta_angle_deg`: Approximate angle between the Sun vector and the orbit plane. Large absolute beta angles correspond to shorter eclipses or no eclipse.
- `critical_beta_angle_deg`: Approximate beta-angle threshold above which Earth eclipse is not expected.
- `eclipse_duration_min`: Approximate eclipse duration per orbit using a circular-orbit cylindrical-shadow model.
- `eclipse_fraction`: Approximate fraction of each orbit spent in eclipse.
- `bstar`: TLE BSTAR drag-like SGP4 fit parameter.
- `ndot_rad_min2`: First time derivative of mean motion from the TLE/SGP4 record.
- `nddot_rad_min3`: Second time derivative of mean motion from the TLE/SGP4 record.
- `rev_number`: Revolution number from the TLE.
- `tle_line1`: Original TLE line 1.
- `tle_line2`: Original TLE line 2.

## Note: TLE mean elements vs osculating Keplerian elements

TLEs do not store instantaneous osculating Keplerian elements. They store mean elements fitted for use with the SGP4 propagator. These mean elements have short-period perturbations removed/absorbed according to the SGP4/TLE model, so they should not be treated as identical to state-vector-derived osculating elements at the same epoch.

This tool exports TLE/SGP4 mean elements and derived quantities computed from them. That makes the output useful for trending and tracking TLE evolution, but it is not a high-fidelity orbit-determination product.

## Note: Eclipse and beta angle

The beta angle and eclipse-duration columns are approximate geometry/trending quantities. They are computed from the TLE mean orbit plane, the Sun direction at the TLE epoch, and a simplified circular-orbit cylindrical-shadow model.

These columns are useful for identifying high-beta periods, no-eclipse periods, and long-term changes in eclipse duration. They should not be treated as precise eclipse-entry/eclipse-exit predictions. For high-fidelity eclipse timing, propagate the spacecraft state over time and perform a time-resolved Sun/Earth shadow intersection calculation.

## License

MIT License. See `LICENSE`.
