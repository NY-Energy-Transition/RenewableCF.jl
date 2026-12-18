# RenewableCF.jl

RenewableCF.jl computes hourly capacity factors (output as a fraction of the plant's rating) of wind and solar
photovoltaic (PV) plants from gridded weather data, and writes them in the series format of
[ACORN](https://github.com/NY-Energy-Transition/ACORN.jl), a production-cost model of the New York grid.

## Purpose

Given a table of sites and an hourly weather table for each, the package computes each site's capacity factor hour by
hour. Wind follows windpowerlib: wind speed at hub height, a correction for air density, and a power curve smoothed for
a fleet of turbines. PV follows pvlib and NREL's PVWatts: the sun's position, irradiance on fixed or tracking modules,
cell temperature, DC output and the inverter. The package can also calibrate wind speeds to an existing fleet's observed
generation, as Staffell and Pfenninger (2016) do, calibrate irradiance in the same way, and correct a weather product's
distribution of clear and cloudy hours against ground stations.

The package reads no weather dataset itself. Code written for each dataset picks each site's grid cell (for example
with `nearest_cells`) and renames the dataset's variables to the columns listed under Getting Started;
[ny-energy-transition](https://github.com/vsrikrish/ny-energy-transition) does this for the TGW simulations.

## Journal reference

None yet.

## Data reference

The package ships the power curves of nine turbines from NREL's turbine-models repository (Duffy 2020,
doi:10.11578/dc.20210112.1, BSD 3-Clause license), in `data/turbines/`; `data/turbines/README.md` gives the commit
they come from. It reads no other data: the weather comes from the caller.

## Installation

### Dependencies

The package needs Julia 1.10 or later. The direct dependencies outside Julia's standard library, at the versions
resolved with Julia 1.12.5:

| Package | Version | Repository Link | DOI |
|---|---|---|---|
| CSV.jl | 0.10.17 | [JuliaData/CSV.jl](https://github.com/JuliaData/CSV.jl) | -- |
| DataFrames.jl | 1.8.3 | [JuliaData/DataFrames.jl](https://github.com/JuliaData/DataFrames.jl) | [10.18637/jss.v107.i04](https://doi.org/10.18637/jss.v107.i04) |
| SolarPosition.jl | 0.5.1 | [JuliaAstro/SolarPosition.jl](https://github.com/JuliaAstro/SolarPosition.jl) | -- |

The parity tests' reference results (`test/reference/`) come from pvlib 0.16.1 and windpowerlib 0.2.2, in a Python
3.12 environment locked in `test/parity/uv.lock`.

### Instructions

The package is not registered. Add it to a project from GitHub:

```
julia --project=<your project> -e 'using Pkg; Pkg.add(url="https://github.com/NY-Energy-Transition/RenewableCF.jl")'
```

For a release, give its tag: `Pkg.add(url="https://github.com/NY-Energy-Transition/RenewableCF.jl", rev="v0.2.0")`. To
change the package, use a local clone with `Pkg.develop(path="<path to the clone>")`.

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

### Further documentation

- [docs/methods.md](docs/methods.md): the wind and PV models step by step, and the code layout;
- [docs/calibration.md](docs/calibration.md): fitting the calibration terms to observed generation, and the clear-sky
  index mapping;
- [docs/parity.md](docs/parity.md): the checks against pvlib and windpowerlib.

## Contribution Guidelines

Propose changes as pull requests to https://github.com/NY-Energy-Transition/RenewableCF.jl.

## API Reference

There is no API documentation site yet. Each exported function has a docstring; [docs/methods.md](docs/methods.md)
lists the source files.

## License

RenewableCF.jl is released under the MIT license (`LICENSE`). The functions in `src/solar/` follow pvlib's
implementations (BSD 3-Clause) closely, and the smoothing and the power and log laws follow windpowerlib's (MIT); their
licenses are in `licenses/`, with the turbine-models license.
