"""Historical geomagnetic indices from `geomagdata` for a given date, so
results are deterministic across runs."""

from typing import SupportsFloat

import geomagdata as gi
import numpy as np
from whenever import Instant


def geomag_params_for(when: Instant) -> dict[str, SupportsFloat | np.ndarray]:
    """Geomagnetic parameters `{f107a, f107, f107p, Ap}` for the `whenever.Instant` `when`.
    `f107a` is the 81-day mean F10.7, `f107` the F10.7 of the day and `f107p`
    the F10.7 of the previous day, all in sfu. `Ap` is the daily Ap index.
    The first call for a given date needs network access."""
    ip = gi.get_indices([when.subtract(hours=24), when], 81)
    return {
        "f107a": float(ip["f107s"].iloc[1]),
        "f107": float(ip["f107"].iloc[1]),
        "f107p": float(ip["f107"].iloc[0]),
        "Ap": float(ip["Ap"].iloc[1]),
    }
