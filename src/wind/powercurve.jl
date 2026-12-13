# Turbine power curves: the shipped NREL curves, interpolation, and smoothing for a fleet of turbines.

"""
    PowerCurve(name, wind_speed, power; rated_kw = NaN, hub_height = NaN)

A turbine's power curve: `power` (fraction of rated power) at increasing `wind_speed` (m/s). Between the points the
curve is linear; below the first point and above the last it is zero, so the last point is the cut-out speed.
"""
struct PowerCurve
    name::String
    wind_speed::Vector{Float64}
    power::Vector{Float64}
    rated_kw::Float64
    hub_height::Float64
    function PowerCurve(name, wind_speed, power; rated_kw = NaN, hub_height = NaN)
        length(wind_speed) == length(power) || throw(DimensionMismatch("wind_speed and power differ in length"))
        length(wind_speed) >= 2 || throw(ArgumentError("a power curve needs at least two points"))
        issorted(wind_speed; lt = <=) || throw(ArgumentError("power curve wind speeds must increase"))
        return new(String(name), Float64.(wind_speed), Float64.(power), Float64(rated_kw), Float64(hub_height))
    end
end

const TURBINE_DIR = joinpath(@__DIR__, "..", "..", "data", "turbines")
const _TURBINES = Dict{String, PowerCurve}()

"""
    turbine_names() -> Vector{String}

Names of the power curves shipped in `data/turbines` (see its README for their source).
"""
turbine_names() = String.(CSV.read(joinpath(TURBINE_DIR, "specs.csv"), DataFrame).name)

"""
    turbine_curve(name) -> PowerCurve

A shipped power curve by name (see [`turbine_names`](@ref)), normalized to rated power, with its rated power and hub
height (`NaN` where the source gives none).
"""
function turbine_curve(name::AbstractString)
    return get!(_TURBINES, String(name)) do
        specs = CSV.read(joinpath(TURBINE_DIR, "specs.csv"), DataFrame)
        row = findfirst(==(name), specs.name)
        row === nothing &&
            throw(ArgumentError("unknown turbine $name; shipped turbines are $(join(specs.name, ", "))"))
        s = specs[row, :]
        curve = CSV.read(joinpath(TURBINE_DIR, "$name.csv"), DataFrame)
        rated = ismissing(s.rated_kw) ? NaN : Float64(s.rated_kw)
        power = Float64.(curve[!, 2])
        if names(curve)[2] == "Power [kW]"
            power ./= rated
        end
        PowerCurve(name, curve[!, 1], power; rated_kw = rated,
                   hub_height = ismissing(s.hub_height_m) ? NaN : s.hub_height_m)
    end
end

# Linear interpolation that is zero outside [xs[1], xs[end]], computed as numpy.interp(x, xs, ys, left=0, right=0).
function _interp_zero(xs::Vector{Float64}, ys::Vector{Float64}, x::Real)
    isnan(x) && return NaN
    (x < xs[1] || x > xs[end]) && return 0.0
    x == xs[end] && return ys[end]
    j = searchsortedlast(xs, x)
    slope = (ys[j + 1] - ys[j]) / (xs[j + 1] - xs[j])
    return slope * (x - xs[j]) + ys[j]
end

"""
    power_fraction(curve, wind_speed)

The curve's output, as a fraction of rated power, at `wind_speed` (m/s).
"""
power_fraction(c::PowerCurve, v::Real) = _interp_zero(c.wind_speed, c.power, v)

"""
    smooth(curve; sigma = v -> 0.6 + 0.2v, block_width = 0.1, wind_speed_range = 15.0, step = 0.1) -> PowerCurve

The curve smoothed for a fleet of turbines that see different wind speeds: each point is the curve averaged over a
normal distribution of wind speeds centered on it, with standard deviation `sigma(v)`. The default, 0.6 + 0.2 v m/s, is
the one windpowerlib names after Staffell and Pfenninger (2016, doi:10.1016/j.energy.2016.08.068).

The average is a sum over offsets from `-wind_speed_range` to `wind_speed_range` m/s spaced `block_width` apart, as in
windpowerlib's `smooth_power_curve`. The smoothed curve is evaluated every `step` m/s from 0 to the cut-out speed plus
`wind_speed_range`, or at `wind_speeds` if they are given.
"""
function smooth(c::PowerCurve; sigma = v -> 0.6 + 0.2v, block_width::Real = 0.1, wind_speed_range::Real = 15.0,
                step::Real = 0.1, wind_speeds = nothing)
    grid = wind_speeds === nothing ? collect(0.0:step:(c.wind_speed[end] + wind_speed_range)) :
           Float64.(collect(wind_speeds))
    values = [_smoothed_value(c, v, Float64(block_width), Float64(wind_speed_range), Float64(sigma(v)))
              for v in grid]
    return PowerCurve(c.name * " (smoothed)", grid, values; rated_kw = c.rated_kw, hub_height = c.hub_height)
end

function _smoothed_value(c::PowerCurve, v::Float64, bw::Float64, range::Float64, σ::Float64)
    σ == 0.0 && return 0.0
    # numpy.arange(-range, range + bw, bw) has ceil((range + bw - (-range)) / bw) points
    n = ceil(Int, ((range + bw) - (-range)) / bw)
    total = 0.0
    for k in 0:(n - 1)
        w = (-range + k * bw) + v
        x = v - w
        gauss = 1 / (σ * sqrt(2π)) * exp(-(x^2) / (2 * σ^2))
        total += bw * _interp_zero(c.wind_speed, c.power, w) * gauss
    end
    return total
end
