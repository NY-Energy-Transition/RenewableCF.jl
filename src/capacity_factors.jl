# Capacity factors for a whole site table.

"""
    capacity_factors(sites, weather; profile, wind_height, upper_height = nothing, density = true, smoothing = true,
                     sun_offset = Minute(0)) -> DataFrame

Hourly capacity factors of every site in `sites` (from [`site_table`](@ref)). `weather` maps each site's `name` to its
weather table; sites in the same grid cell can share one table. Every table needs a `time` column (`DateTime`, UTC),
the same in all of them, and the columns [`wind_capacity_factor`](@ref) (wind) or [`solar_capacity_factor`](@ref)
(PV) lists. The keywords go to those functions.

Returns a `DataFrame` with `time` and one column per site, named by `name`.
"""
function capacity_factors(sites, weather::AbstractDict; profile::WindProfile, wind_height::Real,
                          upper_height = nothing, density::Bool = true, smoothing::Bool = true,
                          sun_offset::Period = Minute(0))
    isempty(sites.name) && throw(ArgumentError("no sites"))
    missing_weather = setdiff(sites.name, keys(weather))
    isempty(missing_weather) || throw(ArgumentError("no weather for $(join(missing_weather, ", "))"))
    time = DateTime.(getproperty(weather[first(sites.name)], :time))
    out = DataFrame(time = time)
    for site in eachrow(sites)
        w = weather[site.name]
        DateTime.(getproperty(w, :time)) == time ||
            throw(ArgumentError("weather for $(site.name) has different times from $(first(sites.name))"))
        out[!, site.name] = if site.kind in WIND_KINDS
            wind_capacity_factor(site, w; profile = profile, wind_height = wind_height, upper_height = upper_height,
                                 density = density, smoothing = smoothing)
        else
            solar_capacity_factor(site, w; sun_offset = sun_offset)
        end
    end
    return out
end
