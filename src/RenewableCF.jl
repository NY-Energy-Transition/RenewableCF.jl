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

include("sites.jl")
include("grid.jl")
include("wind/powercurve.jl")
include("wind/profile.jl")
include("wind/density.jl")
include("wind/wind.jl")

end
