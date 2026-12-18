# Calibration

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

## Clear-sky index mapping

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
