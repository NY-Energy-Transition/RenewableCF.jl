# RenewableCF.jl

RenewableCF.jl computes hourly capacity factors (output as a fraction of the plant's rating) of wind and solar
photovoltaic (PV) plants from gridded weather data, and writes them in the series format of
[ACORN](https://github.com/NY-Energy-Transition/ACORN.jl), a production-cost model of the New York grid.

## Purpose

The package reads no weather dataset itself: it takes a table of sites and, for each site, an hourly weather table
with the columns listed under Getting Started. Code written for each dataset picks each site's grid cell (for example
with `nearest_cells`) and renames the dataset's variables to those columns. The reader for TGW, the IM3 Thermodynamic
Global Warming simulations, will be in [ny-energy-transition](https://github.com/vsrikrish/ny-energy-transition), the
paper repository that uses this package.

For each hour, `wind_capacity_factor` takes these steps:
1. Wind speed at hub height, from one of five profiles: `AtHubHeight` (the dataset's wind is already at hub height),
   `PowerLaw` (a fixed exponent, 1/7 by default), `TwoHeightPowerLaw` (an exponent fitted each hour to wind speeds at
   two heights), `LogLaw` (neutral, with the site's roughness length) and `MoninObukhov` (the log law corrected for
   stability with the Obukhov length; Paulson 1970 for unstable air, Beljaars and Holtslag 1991 for stable air).
2. The calibration u' = max(a u + b, 0), with the site's `speed_scale` a and `speed_offset` b (1 and 0 unless the
   site table gives them).
3. IEC 61400-12-1's correction for air density, with the density at hub height: the power curve is read at
   u (rho / 1.225)^(1/3).
4. The turbine's power curve, smoothed for a fleet of turbines by averaging it over a Gaussian distribution of wind
   speeds with standard deviation 0.6 + 0.2 u m/s (the smoothing windpowerlib names after Staffell and Pfenninger
   2016), then the site's losses.

For each hour, `solar_capacity_factor` takes these steps. The default sky diffuse model, the DC output, the losses and
the inverter are PVWatts version 5's (Dobos 2014); the other steps use the models named, as pvlib implements them:
1. Global horizontal irradiance (GHI), and direct normal and diffuse horizontal irradiance (DNI and DHI) if the
   weather table has them, times the site's `ghi_scale` (the calibration, 1 unless the site table gives it).
2. The sun's position by NREL's Solar Position Algorithm (Reda and Andreas 2004), from SolarPosition.jl.
3. DNI and DHI from GHI by Erbs et al. (1982), unless the weather table has them.
4. The modules' orientation: fixed, or on a single-axis tracker with backtracking.
5. Irradiance on the modules: beam, sky diffuse (Perez et al. 1990 by default, or Hay and Davies 1980, or an
   isotropic sky) and ground-reflected.
6. Reflection losses of the beam at the glass cover (De Soto et al. 2006).
7. Cell temperature by Faiman (2008), DC output by PVWatts' linear model less the site's losses, and the inverter's
   part-load efficiency and clipping at the AC rating.

The package doesn't yet fit `speed_scale`, `speed_offset` or `ghi_scale`; a function that fits them to observed
generation is planned.

`capacity_factors` computes the capacity factors of every site in a site table, and `write_sienna_series` writes them
as ACORN's `wind_<year>.csv` or `solar_<year>.csv`: the year's 8,760 UTC hours with 29 February dropped, relabeled
onto the 2019 calendar.

### Defaults

A site table needs `name`, `kind` (`onshore_wind`, `offshore_wind`, `utility_pv` or `distributed_pv`), `latitude` and
`longitude`. The other parameters (`site_table`'s docstring lists them) default as follows:

| Parameter | Default | Source |
|---|---|---|
| onshore turbine | `2020ATB_NREL_Reference_5.5MW_175`, 120 m hub | one of the land-based reference turbines of NREL's 2020 Annual Technology Baseline (`data/turbines/README.md`) |
| offshore turbine | `2020ATB_NREL_Reference_15MW_240`, 150 m hub | one of the offshore reference turbines of the same |
| wind losses | 0 | this package's choice, on the assumption that the calibration of wind speed absorbs the losses |
| `utility_pv` tracking | single-axis tracking with backtracking, horizontal north-south axis | this package's choice |
| `utility_pv` rotation limit and ground coverage ratio | 45°, 0.3 | PVWatts version 8's defaults (`cmod_pvwattsv8.cpp` in NREL's ssc, commit 1ce14b0) |
| `distributed_pv` | fixed, 20° tilt, facing south | this package's choice |
| DC-to-AC ratio | 1.1 | PVWatts version 8 |
| inverter efficiency | 0.96 | PVWatts version 8 |
| temperature coefficient of power | -0.37 %/°C | PVWatts version 8's standard module |
| PV losses | 14.08 % | PVWatts' default losses (Dobos 2014; pvlib's `pvwatts_losses`) |
| albedo | 0.25 | pvlib's default |
| sky diffuse model | Perez et al. (1990) | PVWatts' model |

`TwoHeightPowerLaw` clamps its exponent to [0, 0.6] and uses 1/7 when either wind speed is below 0.5 m/s. These
bounds are this package's choices.

## Journal reference

None yet.

## Data reference

The package ships the power curves of nine turbines from NREL's turbine-models repository (Duffy 2020,
doi:10.11578/dc.20210112.1, BSD 3-Clause license), in `data/turbines/`; `data/turbines/README.md` gives the commit
they come from. It reads no other data: the weather comes from the caller.

## Installation

### Dependencies

Julia 1.10 or later. The direct dependencies outside Julia's standard library, at the versions resolved with Julia
1.12.5:

| Package | Version | Repository Link | DOI |
|---|---|---|---|
| CSV.jl | 0.10.17 | https://github.com/JuliaData/CSV.jl | -- |
| DataFrames.jl | 1.8.3 | https://github.com/JuliaData/DataFrames.jl | 10.18637/jss.v107.i04 |
| SolarPosition.jl | 0.5.1 | https://github.com/JuliaAstro/SolarPosition.jl | -- |

The parity tests' reference results (`test/reference/`) come from pvlib 0.16.1 and windpowerlib 0.2.2, in a Python
3.12 environment locked in `test/parity/uv.lock`.

### Instructions

The package is not registered. Add it to a project from GitHub:

```
julia --project=<your project> -e 'using Pkg; Pkg.add(url="https://github.com/NY-Energy-Transition/RenewableCF.jl")'
```

or, to change it, from a local clone with `Pkg.develop(path="<path to the clone>")`.

From this repository's root, `julia --project=. test/runtests.jl` runs the tests; `Pkg.test()` runs the same tests in
a fresh environment.

## Getting Started

```julia
using RenewableCF, DataFrames, Dates

sites = site_table(DataFrame(name = ["gen_1", "gen_2"], kind = ["onshore_wind", "utility_pv"],
                             latitude = [42.5, 42.5], longitude = [-76.0, -76.0]))

# one hour of weather at the sites' grid cell; a real table has every hour of a year
cell = DataFrame(time = [DateTime(2019, 6, 21, 17)], wind_speed = [7.0], temperature = [293.0],
                 pressure = [98000.0], ghi = [850.0])

cf = capacity_factors(sites, Dict("gen_1" => cell, "gen_2" => cell); profile = PowerLaw(), wind_height = 10)

# with a full year: write_sienna_series("time_series/historical/wind_2019.csv", cf, 2019; sites = ["gen_1"])
```

Every weather table needs `time` (UTC) and, by kind of plant, these columns:
- wind: `wind_speed` (m/s) at `wind_height` m; `temperature` (K, at 2 m) and `pressure` (Pa, at the surface) for the
  density correction, and `specific_humidity` (kg/kg) if available; `wind_speed_upper` at `upper_height` m for
  `TwoHeightPowerLaw`; `obukhov_length` (m) for `MoninObukhov`; `roughness_length` (m) if it changes from hour to hour.
- PV: `ghi` (W/m^2), `temperature` (K), `wind_speed` (m/s), and `dni` and `dhi` if available. For irradiance averaged
  over the hour ending at the time stamp, pass `sun_offset = Minute(-30)`.

## Checks against pvlib and windpowerlib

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

## Contribution Guidelines

Propose changes as pull requests to https://github.com/NY-Energy-Transition/RenewableCF.jl.

## API Reference

There is no separate API documentation. Each exported function has a docstring. The source files hold:

| File | Contents |
|---|---|
| `src/sites.jl` | site table and defaults |
| `src/grid.jl` | great-circle distance; nearest grid cells on regular and curvilinear grids |
| `src/wind/powercurve.jl` | power curves, the shipped turbines, smoothing for a fleet |
| `src/wind/profile.jl` | wind speed at hub height |
| `src/wind/density.jl` | air density at hub height; the IEC 61400-12-1 correction |
| `src/wind/wind.jl` | a wind plant's capacity factors |
| `src/solar/irradiance.jl` | extraterrestrial irradiance, Erbs, transposition, air mass, reflection losses |
| `src/solar/orientation.jl` | single-axis tracking with backtracking |
| `src/solar/pvsystem.jl` | cell temperature, DC output, inverter |
| `src/solar/solar.jl` | the sun's position; a PV plant's capacity factors |
| `src/capacity_factors.jl` | capacity factors of every site in a site table |
| `src/sienna.jl` | ACORN's series format |

RenewableCF.jl is released under the MIT license (`LICENSE`). The functions in `src/solar/` follow pvlib's
implementations (BSD 3-Clause) closely, and the smoothing and the power and log laws follow windpowerlib's (MIT); their
licenses are in `licenses/`, with the turbine-models license.
