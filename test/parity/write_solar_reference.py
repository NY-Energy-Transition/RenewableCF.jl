"""Write pvlib's results for the cases in RenewableCF.jl's solar parity tests.

Usage, from this folder (the environment pins pvlib and windpowerlib):

    uv run python -I write_solar_reference.py <output folder>

Writes solar_chain.csv: synthetic hourly weather at four PV systems, pvlib's solar position, and the AC output (per
unit of AC rating) of the chain RenewableCF.pv_output computes, built here from pvlib's functions one step at a time:
spa_python, get_extra_radiation, erbs, tracking.singleaxis or a fixed surface, get_relative_airmass,
get_total_irradiance, iam.physical, temperature.faiman, pvsystem.pvwatts_dc and inverter.pvwatts. Hours with the sun
below the horizon or no GHI are 0, as in RenewableCF.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pvlib

# system: (latitude, longitude, tracking, tilt, azimuth, max_angle, gcr, backtrack, transposition)
SYSTEMS = {
    "tracker_perez": (40.7, -74.0, True, 0.0, 180.0, 45.0, 0.3, True, "perez"),
    "tracker_nobacktrack_haydavies": (42.5, -76.0, True, 0.0, 180.0, 60.0, 0.4, False, "haydavies"),
    "fixed_perez": (44.7, -73.5, False, 20.0, 180.0, 45.0, 0.3, True, "perez"),
    "fixed_isotropic": (41.5, -72.9, False, 35.0, 200.0, 45.0, 0.3, True, "isotropic"),
}
DC_AC, GAMMA, LOSSES, ETA, ALBEDO = 1.3, -0.0037, 0.14, 0.96, 0.25


def main(out_dir: str) -> None:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261212)
    days = pd.to_datetime(["2019-01-15", "2019-03-21", "2019-06-21", "2019-09-10", "2019-12-21"], utc=True)
    times = pd.DatetimeIndex(np.concatenate([pd.date_range(d, periods=24, freq="h") for d in days]))
    frames = []
    for name, (lat, lon, tracking, tilt, az, max_angle, gcr, backtrack, model) in SYSTEMS.items():
        sp = pvlib.solarposition.spa_python(times, lat, lon, delta_t=67.0)
        app = sp["apparent_zenith"].to_numpy()
        zen = sp["zenith"].to_numpy()
        azi = sp["azimuth"].to_numpy()
        up = app < 90
        ghi = np.where(up, 1000 * np.cos(np.radians(np.minimum(app, 90))) ** 1.2 * rng.uniform(0.05, 1.0, len(times)), 0.0)
        temp_air = rng.uniform(-20.0, 35.0, len(times))
        wind = rng.uniform(0.0, 12.0, len(times))

        dni_extra = pvlib.irradiance.get_extra_radiation(times).to_numpy()
        e = pvlib.irradiance.erbs(ghi, zen, times)
        dni, dhi = np.asarray(e["dni"]), np.asarray(e["dhi"])
        if tracking:
            t = pvlib.tracking.singleaxis(app, azi, axis_tilt=tilt, axis_azimuth=az, max_angle=max_angle,
                                          backtrack=backtrack, gcr=gcr)
            s_tilt, s_az, aoi = t["surface_tilt"], t["surface_azimuth"], t["aoi"]
        else:
            s_tilt, s_az = np.full(len(times), tilt), np.full(len(times), az)
            aoi = pvlib.irradiance.aoi(s_tilt, s_az, app, azi)
        airmass = pvlib.atmosphere.get_relative_airmass(app)
        poa = pvlib.irradiance.get_total_irradiance(s_tilt, s_az, app, azi, dni, ghi, dhi, dni_extra=dni_extra,
                                                    airmass=airmass, albedo=ALBEDO, model=model)
        iam = pvlib.iam.physical(aoi)
        effective = poa["poa_direct"] * iam + poa["poa_sky_diffuse"] + poa["poa_ground_diffuse"]
        t_cell = pvlib.temperature.faiman(poa["poa_global"], temp_air, wind)
        pdc = pvlib.pvsystem.pvwatts_dc(effective, t_cell, DC_AC, GAMMA) * (1 - LOSSES)
        pac = pvlib.inverter.pvwatts(pdc, 1 / ETA, eta_inv_nom=ETA)
        pac = np.where(up & (ghi > 0), pac, 0.0)

        frames.append(pd.DataFrame({
            "system": name, "time": times.strftime("%Y-%m-%dT%H:%M:%S"), "latitude": lat, "longitude": lon,
            "zenith": zen, "apparent_zenith": app, "azimuth": azi, "ghi": ghi, "temp_air": temp_air,
            "wind_speed": wind, "dni_erbs": dni, "dhi_erbs": dhi, "pac": pac,
        }))
    pd.concat(frames).to_csv(out / "solar_chain.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
