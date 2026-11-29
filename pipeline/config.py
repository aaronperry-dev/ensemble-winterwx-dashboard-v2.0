"""Central configuration: members, levels, domain, per-host rate policies."""
from __future__ import annotations

import os
from dataclasses import dataclass

# --------------------------------------------------------------------------- members
# GEFS has 1 control + 30 perturbed members = 31 total.
MEMBERS: tuple[str, ...] = ("c00",) + tuple(f"p{i:02d}" for i in range(1, 31))


def member_file_prefix(member: str) -> str:
    """c00 -> gec00, p07 -> gep07 (GEFS file naming)."""
    return "gec00" if member == "c00" else f"gep{member[1:]}"


# --------------------------------------------------------------------------- vertical levels
# TMP and RH on these isobaric levels feed the wet-bulb profile. pgrb2a (0.5 deg) only carries
# the "mandatory-ish" levels, pgrb2b carries the rest. Verified against the live S3 inventory.
LEVELS_A: tuple[int, ...] = (1000, 925, 850, 700, 500)
LEVELS_B: tuple[int, ...] = (975, 950, 900, 800, 750, 650, 600, 550, 450, 400)
PLEVELS: tuple[int, ...] = tuple(sorted(LEVELS_A + LEVELS_B, reverse=True))

# --------------------------------------------------------------------------- forecast hours
# GEFS atmos output is every 3 h to f240, then every 6 h to f384.
DEFAULT_MAX_FHR = 240


def forecast_hours(max_fhr: int = DEFAULT_MAX_FHR) -> list[int]:
    hrs = list(range(3, min(max_fhr, 240) + 1, 3))
    hrs += list(range(246, max_fhr + 1, 6))
    return hrs


# --------------------------------------------------------------------------- domain
@dataclass(frozen=True)
class Domain:
    """Regional crop of the global 0.5 deg grid (north-to-south rows, west-to-east columns)."""

    lat_north: float = 60.0
    lat_south: float = 20.0
    lon_west: float = -135.0
    lon_east: float = -50.0
    res: float = 0.5

    @property
    def ny(self) -> int:
        return int(round((self.lat_north - self.lat_south) / self.res)) + 1

    @property
    def nx(self) -> int:
        return int(round((self.lon_east - self.lon_west) / self.res)) + 1

    def to_dict(self) -> dict:
        return {
            "lat_north": self.lat_north,
            "lat_south": self.lat_south,
            "lon_west": self.lon_west,
            "lon_east": self.lon_east,
            "dlat": self.res,
            "dlon": self.res,
            "ny": self.ny,
            "nx": self.nx,
        }


# --------------------------------------------------------------------------- precipitation / snow
# 3-h liquid-equivalent totals below this (mm) are treated as "no precipitation" for p-type.
MIN_PRECIP_MM = 0.05

# Snow-to-liquid ratio mode: "kuchera" (default) or "fixed:<ratio>" e.g. "fixed:12.5".
SLR_MODE = os.environ.get("SLR_MODE", "kuchera")
SLR_MIN, SLR_MAX = 5.0, 30.0

# Further snow-to-liquid ratio methods, each accumulated per member next to the Kuchera snowfall (arrays 5 and 6 of a cumulative file).
SNOW_METHOD_ARRAYS = {"kakq": 5, "cobb": 6}
SNOW_METHOD_ARRAYS_KEYS = tuple(f"snow_{k}" for k in SNOW_METHOD_ARRAYS)
# KAKQ (NWS Wakefield local study): ratio = A * (850-700 hPa thickness in m) + B, clamped.  Coefficients carried over from the earlier
# winter-weather project; the study's own write-up could not be reached, so treat them as provisional (a unit test pins them).
KAKQ_A, KAKQ_B = -0.1621, 257.98
KAKQ_RANGE = (3.0, 40.0)
# Cobb and Waldstreicher: layer snow ratio by layer-mean temperature (deg C), the 2011 table in the NWS MDL "Snow/Liquid Ratio" write-up.
COBB_T_C = (-300, -30, -28, -26, -24, -22, -20, -18, -16, -14, -12, -10, -8, -6, -4, -2, 0, 1, 300)
COBB_LSR = (7.2, 7.2, 6.8, 7, 8.8, 12, 18, 23, 26, 22.5, 17.5, 12, 9.5, 9, 8.5, 7, 3, 0, 0)
COBB_RHI_MIN = 90.0                 # a layer counts as cloud when RH with respect to ice is at least this (%)
COBB_RANGE = (3.0, 30.0)

# --------------------------------------------------------------------------- binary quantization
QPF_MM_PER_COUNT = 0.05   # uint16 cumulative liquid-equivalent  (max 3276 mm)
SNOW_CM_PER_COUNT = 0.1   # uint16 cumulative snowfall            (max 6553 cm)
ZR_MM_PER_COUNT = 0.01    # uint16 cumulative freezing-rain liquid equivalent (max 655 mm)
PL_MM_PER_COUNT = 0.01    # uint16 cumulative sleet / ice-pellet liquid equivalent (max 655 mm)
SWE_MM_PER_COUNT = 0.02   # uint16 cumulative snow liquid equivalent, any snow ratio can be applied in the viewer (max 1310 mm)
CPOFP_CAP_MIN_PCT = 90.0   # the model's liquid-fraction cap on freezing rain applies only where it says at least this % is frozen
FZRA_MAX_T2_C = 1.0    # freezing rain needs a (near-)freezing surface: above this 2 m temperature its share becomes rain
PL_MAX_T2_C = 3.0      # ice pellets survive to the surface only in cold air (RAP/HRRR use <= 3 C): above this their share becomes rain

# --------------------------------------------------------------------------- daily maximum / minimum temperature
# The models publish true maximum / minimum 2 m temperature over a window (GEFS and GEPS: 6 h, IFS ENS: 3 h to F144 and 6 h
# after), so nothing is estimated from the 3-hourly instantaneous values, which would miss the peaks.  The daily values follow
# the NWS convention for Eastern time, in fixed UTC windows (the same in every column of the domain):
#   MaxT of a date = highest 2 m temperature from 12Z to 00Z  (7 am to 7 pm EST)
#   MinT of a date = lowest 2 m temperature from 00Z to 12Z   (7 pm the evening before to 7 am EST), the overnight low
# Only complete windows are published (two 6-hour blocks each), so a run's first or last half-covered window is left out.
TEMP_BLOCK_H = 6
TEMP_WINDOWS_UTC = {"tmax": (12, 24), "tmin": (0, 12)}     # product -> (first hour, hour after the last) of the UTC day
RF_WINDOWS_UTC = {"hi": (12, 24), "wbgt": (12, 24), "wc": (0, 12)}   # real-feel products: both end hours count (see realfeel.py)
RF_START_SLACK_H = 3         # a real-feel window counts as covered when the run's first output hour in it is within this many hours of its start (the run's own hour 0 is never processed)
TEMP_C_PER_COUNT = 0.05      # uint16 counts: deg C = TEMP_C_OFFSET + count * TEMP_C_PER_COUNT  (0 = no data)
TEMP_C_OFFSET = -100.0

# --------------------------------------------------------------------------- data sources
S3_BASE = "https://noaa-gefs-pds.s3.amazonaws.com"
GCS_BASE = "https://storage.googleapis.com/gfs-ensemble-forecast-system"
NOMADS_HTTP_BASE = "https://nomads.ncep.noaa.gov/pub/data/nccf/com/gens/prod"
NOMADS_FILTER_BASE = "https://nomads.ncep.noaa.gov/cgi-bin"

# Order requested: S3 -> Google Cloud -> NOMADS GRIB filter -> NOMADS HTTP.
DEFAULT_SOURCE_ORDER: tuple[str, ...] = ("aws", "gcs", "nomads_filter", "nomads_http")

# Rate policies are *totals for the whole job*; each worker process gets rate / n_workers.
#  - aws/gcs: public object stores, no published per-IP cap; we still self-limit politely.
#  - nomads: NCEP's published policy is 120 hits/minute per IP summed across all NCEP sites
#    (NWS SCN21-32). We stay at 90/min so we never trip it, and the filter + http endpoints
#    share ONE gate because the limit is per IP, not per endpoint.
HOST_POLICIES: dict[str, dict] = {
    "aws": {"rate": 80.0, "burst": 24, "concurrency": 32},
    "gcs": {"rate": 60.0, "burst": 20, "concurrency": 32},
    "nomads": {"rate": 1.5, "burst": 3, "concurrency": 2, "max_404_per_min": 8},
    #  - ecmwf: data.ecmwf.int (ECMWF open data, the primary IFS source).  One request per field and member; the server
    #    answers ~25-30 ranged reads a second, so we stay a little under that.
    #  - ecmwf_aws: the AWS copy of the same files; it answers HTTP 503 "SlowDown" under load, so it is only a fallback.
    #  - msc: dd.weather.gc.ca (Environment and Climate Change Canada datamart, GEPS); whole files, 21 members each.
    "ecmwf": {"rate": 28.0, "burst": 16, "concurrency": 16, "max_404_per_min": 30},
    "ecmwf_aws": {"rate": 10.0, "burst": 6, "concurrency": 6, "max_404_per_min": 30},
    "msc": {"rate": 12.0, "burst": 8, "concurrency": 8, "max_404_per_min": 30},
}

ECMWF_BASE = "https://data.ecmwf.int/forecasts"
ECMWF_AWS_BASE = "https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com"
MSC_BASE = "https://dd.weather.gc.ca"

USER_AGENT = "gefs-winter-wx/1.0 (+https://github.com/{repo})".format(
    repo=os.environ.get("GITHUB_REPOSITORY", "local")
)
