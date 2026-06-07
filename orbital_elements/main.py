"""
Title: main.py
Authors: Aldo Aguilar
Date: 2026-06-06
Description: Entry point for the orbital-elements app. This app fetches
TLEs for a NORAD catalog ID and writes a CSV containing one row per TLE
with the TLE epoch, TLE/SGP4 mean orbital elements, and useful derived
orbit quantities.

Inputs:
    - NORAD catalog ID
    - Optional UTC start/stop time range

Outputs:
    - A CSV containing one row per TLE with tabulated orbital elements
      and derived orbit quantities.
    - Optional PNG plots of each orbital element versus time.

Notes:
    - TLEs contain SGP4-compatible mean elements, not instantaneous
      osculating Keplerian elements. The elements exported here are
      therefore best interpreted as TLE mean elements and derived
      quantities computed from those mean elements.
    - Historical TLE fetching requires Space-Track credentials. Create a
      .env file in the project directory containing SPACE_TRACK_IDENTITY
      and SPACE_TRACK_PASSWORD.

Usage:
    poetry run orbital-elements --norad 68635
    poetry run orbital-elements --norad 68635 --start 2026-05-01 --stop 2026-06-01
    poetry run orbital-elements --norad 68635 --output canvas_elements.csv
    poetry run orbital-elements --norad 68635 --plot
    poetry run orbital-elements --norad 25544 --use-celestrack
    poetry run python -m orbital_elements --norad 68635 --output out.csv
"""

# System imports
from __future__ import annotations
import argparse
import math
import os
import sys
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Iterable

# Third-party imports
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from dotenv import dotenv_values
from astropy import units as u
from astropy.coordinates import get_sun
from astropy.time import Time
from sgp4.api import Satrec

# Global constants
SPACE_TRACK_BASE_URL = "https://www.space-track.org"
CELESTRAK_GP_URL = "https://celestrak.org/NORAD/elements/gp.php"
EARTH_MU_KM3_S2 = 398600.4418
EARTH_RADIUS_KM = 6378.137
EARTH_J2 = 1.08262668e-3
SECONDS_PER_DAY = 86400.0
MINUTES_PER_DAY = 1440.0

@dataclass(frozen=True)
class TLERecord:
    """
    A TLE and its reference epoch.
    """

    epoch: datetime
    line1: str
    line2: str
    source: str

    @property
    def satrec(self) -> Satrec:
        """
        Return an SGP4 satellite record for this TLE.
        """
        return Satrec.twoline2rv(self.line1, self.line2)

def parse_utc_timestamp(value: str) -> datetime:
    """
    Parse an ISO-8601 UTC timestamp into a timezone-aware datetime.

    Accepted examples:
        2026-05-31
        2026-05-31T13:29:00Z
        2026-05-31T13:29:00+00:00

    Invalid dates, such as 2026-05-32T13:29:00Z, raise ValueError.
    """
    text = str(value).strip()
    if text.endswith("Z"):
        text = text[:-1] + "+00:00"

    try:
        if "T" not in text and "+" not in text:
            dt = datetime.fromisoformat(text).replace(tzinfo=timezone.utc)
        else:
            dt = datetime.fromisoformat(text)
    except ValueError as exc:
        raise ValueError(f"Invalid UTC timestamp {value!r}: {exc}") from exc

    if dt.tzinfo is None:
        raise ValueError(f"Timestamp {value!r} is missing a timezone; "
                         f"expected UTC/Z")

    return dt.astimezone(timezone.utc)

def tle_epoch_from_line1(line1: str) -> datetime:
    """
    Parse a TLE line-1 epoch into a timezone-aware UTC datetime.

    TLE epoch format is YYDDD.DDDDDDDD. The NORAD convention maps years
    57-99 to 1957-1999 and 00-56 to 2000-2056.
    """
    epoch_text = line1[18:32].strip()
    year_2 = int(epoch_text[:2])
    day_of_year = float(epoch_text[2:])

    year = 1900 + year_2 if year_2 >= 57 else 2000 + year_2
    jan_1 = datetime(year, 1, 1, tzinfo=timezone.utc)
    return jan_1 + timedelta(days=day_of_year - 1.0)

def fetch_historical_tles_spacetrack(norad_id: int,
                                     start: datetime | None,
                                     stop: datetime | None,
                                     identity: str,
                                     password: str) -> list[TLERecord]:
    """
    Fetch historical GP/TLE records from Space-Track GP_History.

    If start and stop are None, fetch all available TLEs for the NORAD ID.
    Space-Track requires an account and imposes API terms/rate limits;
    avoid repeatedly polling the same large date windows.
    """
    session = requests.Session()

    login = session.post(
        f"{SPACE_TRACK_BASE_URL}/ajaxauth/login",
        data={"identity": identity, "password": password},
        timeout=30,
    )
    login.raise_for_status()

    query_url = (
        f"{SPACE_TRACK_BASE_URL}/basicspacedata/query"
        f"/class/gp_history"
        f"/NORAD_CAT_ID/{norad_id}"
    )

    if start is not None and stop is not None:
        # Space-Track EPOCH range syntax uses YYYY-MM-DD--YYYY-MM-DD. Use
        # dates rather than times so the requested days are fully covered.
        start_date = start.strftime("%Y-%m-%d")
        stop_date = stop.strftime("%Y-%m-%d")
        query_url += f"/EPOCH/{start_date}--{stop_date}"

    query_url += "/orderby/EPOCH asc/format/tle"

    response = session.get(query_url, timeout=120)
    response.raise_for_status()

    lines = [line.strip() for line in response.text.splitlines() if line.strip()]
    if len(lines) % 2 != 0:
        raise RuntimeError(
            "Space-Track returned an odd number of TLE lines; response "
            "may be malformed."
        )

    records: list[TLERecord] = []
    for line1, line2 in zip(lines[0::2], lines[1::2]):
        if not (line1.startswith("1 ") and line2.startswith("2 ")):
            raise RuntimeError(f"Malformed TLE pair:\n{line1}\n{line2}")
        records.append(
            TLERecord(
                epoch=tle_epoch_from_line1(line1),
                line1=line1,
                line2=line2,
                source="space-track-gp-history",
            )
        )

    return deduplicate_and_sort_tles(records)

def fetch_current_tle_celestrak(norad_id: int) -> list[TLERecord]:
    """
    Fetch the latest public GP/TLE from CelesTrak.

    This is a fallback only. It cannot provide a historical TLE table.
    """
    response = requests.get(
        CELESTRAK_GP_URL,
        params={"CATNR": str(norad_id), "FORMAT": "TLE"},
        timeout=30,
    )
    response.raise_for_status()

    lines = [line.strip() for line in response.text.splitlines() if line.strip()]
    tle_lines = [line for line in lines if line.startswith(("1 ", "2 "))]
    if len(tle_lines) < 2:
        raise RuntimeError(f"No TLE returned by CelesTrak for NORAD ID "
                           f"{norad_id}")

    line1, line2 = tle_lines[0], tle_lines[1]
    return [
        TLERecord(
            epoch=tle_epoch_from_line1(line1),
            line1=line1,
            line2=line2,
            source="celestrak-current-gp",
        )
    ]

def deduplicate_and_sort_tles(records: Iterable[TLERecord]) -> list[TLERecord]:
    """
    Sort TLEs by epoch and remove exact duplicate line pairs.
    """
    seen: set[tuple[str, str]] = set()
    unique: list[TLERecord] = []

    for record in sorted(records, key=lambda item: item.epoch):
        key = (record.line1, record.line2)
        if key in seen:
            continue
        seen.add(key)
        unique.append(record)

    return unique

def default_output_path(norad_id: int) -> Path:
    """
    Return the default output CSV path when --output is not supplied.
    """
    return Path(f"{norad_id}_elements.csv")

def load_spacetrack_credentials() -> tuple[str | None, str | None]:
    """
    Load Space-Track credentials from environment variables or a local .env file.
    """
    env_path = Path.cwd() / ".env"
    values = dotenv_values(env_path) if env_path.exists() else {}

    identity = (
        os.environ.get("SPACE_TRACK_IDENTITY")
        or values.get("SPACE_TRACK_IDENTITY")
    )
    password = (
        os.environ.get("SPACE_TRACK_PASSWORD")
        or values.get("SPACE_TRACK_PASSWORD")
    )

    return identity, password

def orbit_normal_unit_vector(inclination_rad: float,
                             raan_rad: float) -> np.ndarray:
    """
    Return the unit angular-momentum vector for the TLE mean orbit plane.
    """
    return np.array(
        [
            math.sin(raan_rad) * math.sin(inclination_rad),
            -math.cos(raan_rad) * math.sin(inclination_rad),
            math.cos(inclination_rad),
        ],
        dtype=float,
    )

def sun_unit_vector(when_utc: datetime) -> np.ndarray:
    """
    Return the geocentric Sun direction unit vector at a UTC datetime.
    """
    sun_position_km = get_sun(Time(when_utc)).cartesian.xyz.to_value(u.km)
    return sun_position_km / np.linalg.norm(sun_position_km)

def beta_angle_deg(inclination_rad: float,
                   raan_rad: float,
                   when_utc: datetime) -> float:
    """
    Estimate the orbit beta angle from the TLE mean orbit plane and Sun direction.

    Positive/negative sign indicates which side of the orbit plane the Sun is on.
    """
    orbit_normal = orbit_normal_unit_vector(inclination_rad, raan_rad)
    sun_direction = sun_unit_vector(when_utc)
    sin_beta = float(np.clip(np.dot(orbit_normal, sun_direction), -1.0, 1.0))
    return math.degrees(math.asin(sin_beta))

def estimate_eclipse_geometry(semi_major_axis_km: float,
                              beta_deg: float,
                              period_min: float) -> tuple[float, float, float]:
    """
    Estimate critical beta angle, eclipse duration, and eclipse fraction.

    This uses a circular-orbit cylindrical-shadow approximation based on
    semi-major axis and beta angle. It is useful for trend analysis, but
    it is not a high-fidelity eclipse-entry/eclipse-exit propagator.
    """
    radius_ratio = min(1.0, EARTH_RADIUS_KM / semi_major_axis_km)
    critical_beta_rad = math.asin(radius_ratio)
    beta_rad = math.radians(abs(beta_deg))

    if beta_rad >= critical_beta_rad:
        return math.degrees(critical_beta_rad), 0.0, 0.0

    denominator = math.cos(beta_rad)
    if denominator <= 0.0:
        return math.degrees(critical_beta_rad), 0.0, 0.0

    eclipse_argument = (
        math.sqrt(max(0.0, 1.0 - radius_ratio**2)) / denominator
    )
    eclipse_argument = float(np.clip(eclipse_argument, -1.0, 1.0))

    eclipse_fraction = math.acos(eclipse_argument) / math.pi
    eclipse_duration_min = eclipse_fraction * period_min

    return math.degrees(critical_beta_rad), eclipse_duration_min, eclipse_fraction

def tle_to_elements(record: TLERecord) -> dict[str, object]:
    """
    Convert one TLE record into tabulated TLE mean elements and derived quantities.
    """
    sat = record.satrec

    inclination_rad = sat.inclo
    raan_rad = sat.nodeo
    eccentricity = sat.ecco
    argp_rad = sat.argpo
    mean_anomaly_rad = sat.mo
    mean_motion_rad_min = sat.no_kozai

    mean_motion_rad_s = mean_motion_rad_min / 60.0
    mean_motion_rev_day = mean_motion_rad_min * MINUTES_PER_DAY / (2.0 * math.pi)
    semi_major_axis_km = (EARTH_MU_KM3_S2 / mean_motion_rad_s**2) ** (1.0 / 3.0)
    semi_latus_rectum_km = semi_major_axis_km * (1.0 - eccentricity**2)
    perigee_radius_km = semi_major_axis_km * (1.0 - eccentricity)
    apogee_radius_km = semi_major_axis_km * (1.0 + eccentricity)
    perigee_altitude_km = perigee_radius_km - EARTH_RADIUS_KM
    apogee_altitude_km = apogee_radius_km - EARTH_RADIUS_KM
    period_min = 2.0 * math.pi / mean_motion_rad_min

    j2_scale = EARTH_J2 * (EARTH_RADIUS_KM / semi_latus_rectum_km) ** 2
    raan_precession_rad_s = (
        -1.5 * j2_scale * mean_motion_rad_s * math.cos(inclination_rad)
    )
    argp_precession_rad_s = (
        0.75
        * j2_scale
        * mean_motion_rad_s
        * (5.0 * math.cos(inclination_rad) ** 2 - 1.0)
    )
    beta_deg = beta_angle_deg(inclination_rad, raan_rad, record.epoch)
    critical_beta_deg, eclipse_duration_min, eclipse_fraction = estimate_eclipse_geometry(
        semi_major_axis_km,
        beta_deg,
        period_min,
    )

    return {
        "epoch": record.epoch.isoformat(),
        "inclination_deg": math.degrees(inclination_rad),
        "raan_deg": math.degrees(raan_rad),
        "eccentricity": eccentricity,
        "argp_deg": math.degrees(argp_rad),
        "mean_anomaly_deg": math.degrees(mean_anomaly_rad),
        "mean_motion_rev_day": mean_motion_rev_day,
        "period_min": period_min,
        "semi_major_axis_km": semi_major_axis_km,
        "perigee_altitude_km": perigee_altitude_km,
        "apogee_altitude_km": apogee_altitude_km,
        "raan_precession_deg_day": math.degrees(raan_precession_rad_s) * SECONDS_PER_DAY,
        "argp_precession_deg_day": math.degrees(argp_precession_rad_s) * SECONDS_PER_DAY,
        "beta_angle_deg": beta_deg,
        "critical_beta_angle_deg": critical_beta_deg,
        "eclipse_duration_min": eclipse_duration_min,
        "eclipse_fraction": eclipse_fraction,
        "bstar": sat.bstar,
        "ndot_rad_min2": sat.ndot,
        "nddot_rad_min3": sat.nddot,
        "rev_number": sat.revnum,
        "tle_line1": record.line1,
        "tle_line2": record.line2,
    }

def plot_orbital_elements(df: pd.DataFrame, plot_dir: Path) -> None:
    """
    Save one PNG plot per selected orbital element versus TLE epoch.
    """
    plot_dir.mkdir(parents=True, exist_ok=True)

    plot_columns = [
        "inclination_deg",
        "raan_deg",
        "eccentricity",
        "argp_deg",
        "mean_anomaly_deg",
        "mean_motion_rev_day",
        "period_min",
        "semi_major_axis_km",
        "perigee_altitude_km",
        "apogee_altitude_km",
        "raan_precession_deg_day",
        "argp_precession_deg_day",
        "beta_angle_deg",
        "critical_beta_angle_deg",
        "eclipse_duration_min",
        "eclipse_fraction",
        "bstar",
    ]

    plot_df = df.copy()
    plot_df["epoch"] = pd.to_datetime(plot_df["epoch"])

    for column in plot_columns:
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.plot(plot_df["epoch"], plot_df[column], marker=".", linestyle="-")
        ax.set_xlabel("TLE epoch")
        ax.set_ylabel(column)
        ax.set_title(f"{column} vs time")
        ax.grid(True)
        fig.autofmt_xdate()
        fig.tight_layout()
        fig.savefig(plot_dir / f"{column}.png", dpi=150)
        plt.close(fig)

    print(f"Wrote orbital element plots to {plot_dir}")

def compute_elements(norad_id: int,
                     output_csv: Path,
                     start: datetime | None,
                     stop: datetime | None,
                     allow_celestrak_fallback: bool,
                     make_plots: bool,
                     plot_dir: Path) -> None:
    """
    Fetch TLEs, compute orbital element table, and write output CSV.
    """
    identity, password = load_spacetrack_credentials()

    if identity and password:
        if start is not None and stop is not None:
            print(f"Space-Track: Welcome {identity}! Fetching TLEs for NORAD ID "
                  f"{norad_id} from {start.date()} to {stop.date()}...")
        else:
            print(f"Space-Track: Welcome {identity}! Fetching all available TLEs "
                  f"for NORAD ID {norad_id}...")

        tles = fetch_historical_tles_spacetrack(norad_id, start, stop, identity, password)

        if tles:
            print(f"Fetched {len(tles)} TLE(s) from Space-Track spanning "
                  f"{tles[0].epoch} to {tles[-1].epoch}")

    elif allow_celestrak_fallback:
        print("Space-Track credentials not found. Falling back to the "
              "latest CelesTrak TLE. This will return only one TLE.")
        tles = fetch_current_tle_celestrak(norad_id)
        print(f"Fetched 1 TLE from CelesTrak with epoch {tles[0].epoch}")

    else:
        raise RuntimeError(
            "Historical TLE fetching requires Space-Track credentials. "
            "Create a .env file in the project directory with "
            "SPACE_TRACK_IDENTITY and SPACE_TRACK_PASSWORD, or pass "
            "--use-celestrack to use only the latest CelesTrak TLE."
        )

    if not tles:
        raise RuntimeError(f"No TLEs found for NORAD ID {norad_id}")

    rows = [tle_to_elements(record) for record in tles]
    df = pd.DataFrame(rows)
    df.to_csv(output_csv, index=False)

    print(f"Wrote {len(df)} TLE element rows to {output_csv}")

    if make_plots:
        plot_orbital_elements(df, plot_dir)

def build_arg_parser() -> argparse.ArgumentParser:
    """
    Build the command-line parser.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Fetch TLEs for a NORAD ID and write tabulated TLE mean "
            "orbital elements plus useful derived quantities."
        )
    )
    parser.add_argument(
        "--norad",
        type=int,
        required=True,
        help="NORAD catalog ID",
    )
    parser.add_argument(
        "--start",
        type=str,
        default=None,
        help="Optional UTC start date/time for historical TLE query",
    )
    parser.add_argument(
        "--stop",
        type=str,
        default=None,
        help="Optional UTC stop date/time for historical TLE query",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional output CSV path. Defaults to <norad>_elements.csv.",
    )
    parser.add_argument(
        "--plot",
        action="store_true",
        help="Save one PNG plot per selected orbital element versus time.",
    )
    parser.add_argument(
        "--plot-dir",
        type=Path,
        default=Path("plots"),
        help="Directory for plots when --plot is supplied. Defaults to plots/.",
    )
    parser.add_argument(
        "--use-celestrack",
        action="store_true",
        help=(
            "Use the latest CelesTrak TLE when Space-Track credentials "
            "are not set. This returns only one current TLE."
        ),
    )
    return parser

def main(argv: list[str] | None = None) -> int:
    """
    CLI entry point.
    """
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    try:
        if (args.start is None) != (args.stop is None):
            raise ValueError("--start and --stop must be supplied together")

        start = parse_utc_timestamp(args.start) if args.start is not None else None
        stop = parse_utc_timestamp(args.stop) if args.stop is not None else None

        if start is not None and stop is not None and start >= stop:
            raise ValueError("--start must be earlier than --stop")

        compute_elements(
            norad_id=args.norad,
            output_csv=(args.output if args.output is not None else default_output_path(args.norad)),
            start=start,
            stop=stop,
            allow_celestrak_fallback=args.use_celestrack,
            make_plots=args.plot,
            plot_dir=args.plot_dir,
        )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    return 0

if __name__ == "__main__":
    raise SystemExit(main())

# ----------------------------------------------------------------------