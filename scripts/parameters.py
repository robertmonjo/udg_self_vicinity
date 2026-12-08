"""
Single source of the inputs of the analysis.

Every literature value and numerical setting used by the scripts lives in
``parameters.json`` at the root of the repository, each with its unit and the
reference it comes from. Only universal constants and unit conversions are
written here.

    from parameters import par, source

    par("mond.a0")       # 1.2e-10
    source("mond.a0")    # 'McGaugh, Lelli & Schombert (2016), ...'

Run it to print every input with its unit and source.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PARAMETERS = ROOT / "parameters.json"
SAMPLE = ROOT / "data" / "gas_rich_udgs.csv"

# universal constants and unit conversions
G_SI = 6.67430e-11          # gravitational constant, m^3 kg^-1 s^-2 (CODATA 2018)
MSUN_KG = 1.98847e30         # solar mass, kg
C_KMS = 299792.458           # speed of light, km/s
KPC_M = 3.0856775814913673e19  # metres per kpc
KPC_PER_MPC = 1000.0
KM_PER_M = 1.0e-3
GYR_S = 1.0e9 * 365.25 * 86400.0   # seconds per gigayear (Julian year)
G = G_SI * MSUN_KG / KPC_M * KM_PER_M ** 2   # kpc (km/s)^2 / Msun


@lru_cache(maxsize=1)
def _table() -> dict:
    with open(PARAMETERS, encoding="utf-8") as fh:
        return json.load(fh)


def _entry(key: str) -> dict:
    section, name = key.split(".")
    try:
        return _table()[section][name]
    except KeyError:
        raise KeyError(f"{key} is not in {PARAMETERS}") from None


def par(key: str):
    """The value of a parameter, in the unit declared beside it."""
    return _entry(key)["value"]


def unit(key: str) -> str:
    return _entry(key)["unit"]


def source(key: str) -> str:
    return _entry(key)["source"]


def main() -> None:
    for section, entries in _table().items():
        print(f"[{section}]")
        for name, entry in entries.items():
            print(f"  {name} = {entry['value']} {entry['unit']}")
            print(f"      {entry['source']}")


if __name__ == "__main__":
    main()
