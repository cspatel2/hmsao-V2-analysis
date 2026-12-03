"""Compares this package's Ovation Prime energy-flux map with NOAA SWPC's
live aurora grid (`ovation_aurora_latest.json`), for the Northern
Hemisphere at the grid's forecast time, both driven by the current
real-time solar wind.

The NOAA grid is a 0-100 intensity and not an energy flux, so the
comparison reports spatial correlation and a fitted scale.

Usage:
    python examples/compare_ovation_noaa.py
"""

import numpy as np
import requests
from glowrs.itm.igrf import IgrfBuilder
from glowrs.itm.ovation_prime import OvationPrimeBuilder, realtime_coupling_function
from whenever import Instant

NOAA_GRID_URL = "https://services.swpc.noaa.gov/json/ovation_aurora_latest.json"
KINDS = ("diffuse-electron", "monoenergetic", "broadband")

noaa = requests.get(NOAA_GRID_URL, timeout=60).json()
valid_at = Instant.parse_iso(noaa["Forecast Time"])
lon, lat, intensity = np.array(noaa["coordinates"], dtype=float).T
north = lat >= 40.0
lon, lat, intensity = lon[north], lat[north], intensity[north]

dfdt = realtime_coupling_function()
if dfdt is None:
    raise SystemExit("no valid real-time solar wind window")
print(f"NOAA observation time {noaa['Observation Time']}, forecast {noaa['Forecast Time']}")
print(f"real-time dFdt = {dfdt:.1f}")

igrf = IgrfBuilder().build()
ovation = OvationPrimeBuilder(interpolate_geographic=True).build()
flux = {
    kind: ovation.evaluate(kind, "energy", valid_at, dfdt).flux_at_geographic_batch(
        igrf, valid_at, lat, lon
    )
    for kind in KINDS
}
flux["sum"] = sum(flux[kind] for kind in KINDS)

print(f"\n{'component':>18} {'corr':>7} {'scale':>9} {'peak lat':>9} {'peak lon':>9}")
for name, values in {**flux, "NOAA": intensity}.items():
    peak = np.argmax(values)
    corr = np.corrcoef(values, intensity)[0, 1] if np.std(values) > 0 else float("nan")
    scale = float(values @ intensity / (values @ values)) if np.any(values) else float("nan")
    print(f"{name:>18} {corr:7.3f} {scale:9.3g} {lat[peak]:9.1f} {lon[peak]:9.1f}")

print(f"\n{'lon':>5} {'NOAA peak lat':>14} {'ours peak lat':>14}")
for longitude in range(0, 360, 30):
    column = lon == longitude
    print(
        f"{longitude:5d} {lat[column][np.argmax(intensity[column])]:14.0f}"
        f" {lat[column][np.argmax(flux['sum'][column])]:14.0f}"
    )
