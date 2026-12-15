"""
    RenewableCF

Hourly capacity factors of wind and solar plants from gridded weather data.

The package knows no dataset. It takes a table of sites and, for each site, an hourly weather table with standard
columns (see [`capacity_factors`](@ref)); a dataset's own reader picks the grid cells (see [`nearest_cells`](@ref)) and
renames its variables to those columns.
"""
module RenewableCF

using CSV
using DataFrames
using Dates
using SolarPosition: SolarPosition, Observer, SPA, solar_position
using Statistics

export KINDS, site_table, nearest_cells, haversine_km
export PowerCurve, turbine_names, turbine_curve, power_fraction, smooth, fleet_curve
export WindProfile, AtHubHeight, PowerLaw, TwoHeightPowerLaw, LogLaw, MoninObukhov, psi_m, hub_speed
export air_density, density_corrected_speed, wind_capacity_factor
export extra_radiation, erbs, aoi_projection, aoi, ground_diffuse, isotropic, haydavies, perez, relative_airmass,
       iam_physical
export projected_solar_zenith_angle, tracker_surface, singleaxis
export faiman, pvwatts_dc, pvwatts_inverter
export sun_position, solar_capacity_factor, pv_output
export capacity_factors, standard_hours, write_sienna_series
export online_capacity, fit_wind, calibrate_wind, fit_pv, fit_pv_losses
export clearsky_haurwitz, hour_means, kc_table, KcMapping, fit_kc_mapping, apply_kc_mapping, correct_ghi,
       kc_mapping_table

include("sites.jl")
include("grid.jl")
include("wind/powercurve.jl")
include("wind/profile.jl")
include("wind/density.jl")
include("wind/wind.jl")
include("solar/irradiance.jl")
include("solar/orientation.jl")
include("solar/pvsystem.jl")
include("solar/solar.jl")
include("solar/clearsky.jl")
include("capacity_factors.jl")
include("calibration.jl")
include("sienna.jl")

end
