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

`fit_wind` and `fit_pv` fit `speed_scale`, `speed_offset` and `ghi_scale` to the observed generation of a fleet of
plants, and `calibrate_wind` sets `speed_scale` and `speed_offset` for other wind sites from a fitted bias (see
Calibration). In place of `ghi_scale`, `fit_kc_mapping` and `correct_ghi` correct the distribution of a weather
product's GHI against ground measurements, and `fit_pv_losses` then fits the PV losses to the observed generation (see
Clear-sky index mapping).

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

## Calibration

Capacity factors from a reanalysis can be biased by tens of percent, by different amounts in different regions: Staffell
and Pfenninger (2016, Energy 114:1224-1239, doi:10.1016/j.energy.2016.08.068) found that MERRA and MERRA-2 overestimate
wind output by 50 % in northwest Europe and underestimate it by 30 % around the Mediterranean. The site table's
calibration terms correct the weather before the power curve or the PV model: hub-height wind speed u becomes
u' = max(a u + b, 0), with `speed_scale` a and `speed_offset` b (m/s), and GHI (with DNI and DHI, if the weather table
has them) is multiplied by `ghi_scale`. The bound at 0 is this package's; it keeps the corrected speed non-negative when
b is negative.

Staffell and Pfenninger (section 3.2) assume that the error lies in the wind speeds rather than in their conversion to
output. On that assumption, a wind correction fitted to an existing fleet carries over to sites with other turbines:
`calibrate_wind` applies a fleet's bias ε to other wind sites and recomputes each site's b. On the matching assumption
that the error lies in the irradiance, a fitted `ghi_scale` applies to other PV plants as it is. The package ships no
fitted terms; they belong to the weather dataset and the region.

`fit_wind` and `fit_pv` fit the terms to a fleet's observed generation. Each takes:
- the fleet's site table, all of one kind of plant;
- each site's weather table, as `capacity_factors` takes them;
- a table of observed generation;
- the keyword `capacity`: the capacity online (MW) in each hour, as a table like `online_capacity`'s; without it, the
  fit builds one from the site table's `capacity`, `online_date` and `retirement_date`.

The table of observed generation has `generation` and one of three columns that set its periods: `time` for hours (on
the weather's UTC time stamps, with `generation` in MW), `month` for months or `year` for years (UTC calendar months and
years, with `generation` in MWh). An optional `site` column says which sites each row covers: a site's `name`, a vector
of names, or `missing` for the whole fleet, the default. A table can mix rows for single plants, groups of plants and
the whole fleet, and rows can overlap: an hour that falls in two rows counts in each. The simulated generation of a row
is the sum, over the hours of its period and the sites it covers, of capacity online times capacity factor. A fit uses
the rows whose period lies in the weather. For a month or a year, the weather must cover every hour of it; partly
covered months and years are left out, with a warning. Weather with 29 February dropped therefore loses the February of
each leap year from a monthly table, and each leap year from an annual one. A fit also leaves out rows whose generation
is missing, and rows with missing weather at a site that the row covers and that is online. An hourly table can have
gaps; hours without a row are not used.

`fit_wind` has two methods:
1. `method = :energy`, the default, is Staffell and Pfenninger's (2016, section 3.2) correction. The bias ε is the ratio
   of the observed to the simulated generation summed over the fitted rows (their eq. 2). Every site gets
   a = 0.6 ε + 0.2 (their eq. 6), a relation they chose for simplicity and to reduce the likelihood of over-fitting; it
   needs only the long-run observed output. Each site's b is the one for which its generation from the corrected speeds
   (their eq. 5) is ε times its uncorrected generation (their eq. 4), both summed over the hours of the rows that cover
   the site, with each hour weighted by the capacity online. The package finds b by bisection. The offset b differs from
   site to site, since it depends on the turbine and the distribution of wind speeds. `calibrate_wind` applies a fitted
   ε to other sites, computing each site's b over its weather table's hours. Since b depends on the hours it is computed
   over, call `calibrate_wind` once on the whole weather record rather than year by year. Staffell and Pfenninger split
   a country's bias between onshore and offshore farms (their eq. 3); here each fleet is one kind of plant, and eq. 3
   isn't used.
2. `method = :least_squares` fits one a and one b for the whole fleet that minimize the sum of squared differences
   between the observed and simulated generation of the rows. Staffell and Pfenninger mention fitting a and b to
   minimize the error in seasonal or hourly capacity factors, or in their distribution, but don't do it (section 3.2).
   This method needs hourly observations. It searches for a in [0.2, 2], and for b in [-5, 5] m/s at each trial value of
   a (the keywords `scale_bounds` and `offset_bounds`), by golden-section search, which assumes that the sum of squares
   has a single minimum in each interval.

`fit_pv` finds the `ghi_scale` for which the simulated generation, summed over the fitted rows, equals the observed
generation. Pfenninger and Staffell (2016, Energy 114:1251-1265, doi:10.1016/j.energy.2016.08.060, section
3.4) correct PV output by multiplying the simulated capacity factors by a factor; scaling the irradiance instead keeps
the correction on the weather, like the wind correction, and the output within the inverter's rating.

Each fit returns the terms, ε, and a table of the observed, uncorrected and corrected generation of each fitted row.

This example fits the wind correction to synthetic weather and observations, then applies it to a new site:

```julia
using RenewableCF, DataFrames, Dates

# the existing fleet: two plants with NREL's composite power curves; the second came online in July 2019
fleet = site_table(DataFrame(name = ["plant_1", "plant_2"], kind = "onshore_wind", latitude = [42.6, 42.9],
                             longitude = [-75.9, -76.4],
                             turbine = ["IEC_Class2_Normalized_Industry_Composite",
                                        "IEC_Class3_Normalized_Industry_Composite"],
                             hub_height = [80.0, 90.0], capacity = [100.0, 78.0],
                             online_date = [missing, Date(2019, 7, 1)]))

# a year of synthetic weather at both plants, in place of a weather dataset's
t = collect(DateTime(2019, 1, 1):Hour(1):DateTime(2019, 12, 31, 23))
cell = DataFrame(time = t, wind_speed = 5 .+ 3 .* sin.(2π .* (1:8760) ./ 24) .* cos.(2π .* (1:8760) ./ 113),
                 temperature = fill(283.0, 8760), pressure = fill(99000.0, 8760))
weather = Dict("plant_1" => cell, "plant_2" => cell)

# observed monthly generation (MWh), in place of EIA-923's
observed = DataFrame(month = Date(2019, 1):Month(1):Date(2019, 12),
                     generation = [fill(18_000.0, 6); fill(32_000.0, 6)])

fit = fit_wind(fleet, weather, observed; profile = PowerLaw(), wind_height = 10)
fit.epsilon       # 0.606
fit.speed_scale   # 0.564
fit.speed_offset  # [1.69, 1.62] m/s

# the same correction for a new site with another turbine
new = site_table(DataFrame(name = ["new_1"], kind = "onshore_wind", latitude = [42.7], longitude = [-75.5]))
new = calibrate_wind(new, Dict("new_1" => cell), fit.epsilon; profile = PowerLaw(), wind_height = 10)
new.speed_offset  # [1.76] m/s
```

### Clear-sky index mapping

Scaling irradiance by one factor corrects a product's mean but not the distribution of its hours: a product with too
many clear hours and too few cloudy ones keeps them after scaling. The clear-sky index kc, GHI over clear-sky GHI,
separates the clouds from the sun's position, and the functions below map a product's kc onto that of ground stations,
month by month. They need only hourly GHI, times and places, so they apply to any weather product.
- `kc_table(ghi, times, latitude, longitude)` gives the kc of one place's series, with Haurwitz's clear-sky GHI
  (`clearsky_haurwitz`; Reno, Hansen and Stein 2012, SAND2012-2389, eq. 18) at the sun's position at the middle of
  each hour. Hours with cos z below 0.15 have no kc: near sunrise and sunset small errors in GHI or in the clear-sky
  model give large errors in kc.
- `fit_kc_mapping(observed, reference)` takes the kc tables of the ground stations and of the product's cells, each
  stacked into one table, and stores for each month the quantiles (1 % to 99 %) of each sample over a three-month
  window centered on the month.
- `correct_ghi(mapping, ghi, times, latitude, longitude)` corrects one place's series by quantile delta mapping
  (Cannon, Sobie and Murdock 2015, doi:10.1175/JCLI-D-14-00754.1) in its ratio form: a kc value x at quantile level
  τ of its own series becomes Q_obs(τ) x / Q_ref(τ), with Q_obs and Q_ref interpolated linearly between the stored
  quantiles and held at the end quantiles beyond them. On the pooled product sample that the mapping was fitted to,
  this is quantile mapping; a single place, period or climate keeps its departure from the pooled sample at each
  quantile. Corrected kc is capped at the month's largest observed kc. Hours with the sun up but cos z below 0.15 take
  the month's ratio of corrected to uncorrected GHI over the reference's hours with cos z from 0.15 to 0.30.
- `kc_mapping_table` and `KcMapping(table)` write a mapping as a table and read it back.

The correction expects hour means stamped at the end of their hour: `hour_means` makes them from instantaneous
values (given the times, it starts afresh after a gap), and `capacity_factors` and `fit_pv_losses` then need
`sun_offset = Minute(-30)`. It corrects GHI only: drop DNI and DHI from the weather table, so that the PV model splits
the corrected GHI by Erbs et al. (1982). After the correction, `fit_pv_losses` fits one DC loss for a fleet to its
observed generation, as `fit_pv` fits `ghi_scale`, and the fitted loss becomes the site table's `losses`; it takes up
the bias that remains, in the plants rather than in the weather. Leave `ghi_scale` at 1 with corrected weather.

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
| `src/solar/clearsky.jl` | clear-sky GHI; mapping of the clear-sky index onto ground measurements |
| `src/capacity_factors.jl` | capacity factors of every site in a site table |
| `src/calibration.jl` | capacity online; fitting the calibration terms and the PV losses to observed generation |
| `src/sienna.jl` | ACORN's series format |

RenewableCF.jl is released under the MIT license (`LICENSE`). The functions in `src/solar/` follow pvlib's
implementations (BSD 3-Clause) closely, and the smoothing and the power and log laws follow windpowerlib's (MIT); their
licenses are in `licenses/`, with the turbine-models license.
