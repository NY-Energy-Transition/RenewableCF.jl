# Checks against pvlib and windpowerlib

Largest differences from the Python libraries the package follows, on the tests' synthetic inputs (measured 12
December 2026):

| Step | Reference | Largest difference |
|---|---|---|
| solar position | pvlib `spa_python` | 4e-8° in zenith, 2e-7° in azimuth |
| Erbs decomposition | pvlib `erbs` | 1.4e-12 W/m^2 |
| PV chain from GHI to AC output, four systems (trackers with and without backtracking, two fixed arrays; Perez, Hay–Davies and isotropic skies), given pvlib's solar position | pvlib's functions one step at a time | 4.4e-16 of the AC rating |
| the same, with SolarPosition.jl's solar position | | 1.9e-9 of the AC rating |
| power curve smoothing | windpowerlib `smooth_power_curve` | 1.1e-16 of rated power |
| power law and log law | windpowerlib `hellman` and `logarithmic_profile` | 7e-15 m/s |

To regenerate the reference results, run these commands in `test/parity/`:

```
uv run python -I write_wind_reference.py ../../data/turbines/2020ATB_NREL_Reference_5.5MW_175.csv ../reference
uv run python -I write_solar_reference.py ../reference
```
