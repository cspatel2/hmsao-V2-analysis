#%%
import annoray as ar
from pathlib import Path
from datetime import timezone
from glowrs.examples import RayListAperture, Observer, ObservationPlan, VerField
from glowrs.itm import igrf
from whenever import Instant
from whenever import Time
from datetime import datetime
import astropy.units as u
# %%
when = Instant(datetime(2025,11,17, 17, 47, 0, tzinfo=timezone.utc))
glat, glon, height =67.8*u.deg,20.4*u.deg, 420*u.m
azimuth, elevation = 0 * u.deg, 90 * u.deg # north, zenith
# %% Number of energy bins
aperture = RayListAperture.from_pairs([(azimuth, elevation)])
observer = Observer( lat=glat, lon=glon, height=height, aperture=aperture, boresight_azimuth=0*u.deg, boresight_elevation=0*u.deg)
#%%
plan = ObservationPlan.build(observer=observer, time=when)
geomag_params = igrf.GeoMagParams.from_location(glat, glon, height, when)
#%%
grid = plan.atmosphere_grid(geomag_params=geomag_params)
physics = grid.run(builder)
field = VerField.build(physics, "5577")
brightness = field.observe_aperture(plan).item()  # ph / cm^2 / s, one ray
#%%
