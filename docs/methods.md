# Methods

## Wind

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

`TwoHeightPowerLaw` clamps its exponent to [0, 0.6] and uses 1/7 when either wind speed is below 0.5 m/s. These
bounds are this package's choices.

## Solar PV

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

## Calibration

`fit_wind` and `fit_pv` fit `speed_scale`, `speed_offset` and `ghi_scale` to the observed generation of a fleet of
plants, and `calibrate_wind` sets `speed_scale` and `speed_offset` for other wind sites from a fitted bias. In place of
`ghi_scale`, `fit_kc_mapping` and `correct_ghi` correct the distribution of a weather product's GHI against ground
measurements, and `fit_pv_losses` then fits the PV losses to the observed generation. [calibration.md](calibration.md)
describes the fits and the clear-sky index mapping.

## ACORN's series

`capacity_factors` computes the capacity factors of every site in a site table, and `write_sienna_series` writes them
as ACORN's `wind_<year>.csv` or `solar_<year>.csv`: the year's 8,760 UTC hours with 29 February dropped, relabeled
onto the 2019 calendar.

## Code layout

Each exported function has a docstring. The source files hold:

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
