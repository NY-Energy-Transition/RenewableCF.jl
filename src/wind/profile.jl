# Wind speed at hub height from wind speed at a reference height.

"""
How to get wind speed at hub height from a weather table's wind speed. See [`AtHubHeight`](@ref),
[`PowerLaw`](@ref), [`TwoHeightPowerLaw`](@ref), [`LogLaw`](@ref) and [`MoninObukhov`](@ref).
"""
abstract type WindProfile end

"""
    AtHubHeight()

The weather table's `wind_speed` is already at hub height (for example a dataset's 100 m wind for turbines with 100 m
hubs), and is used as given.
"""
struct AtHubHeight <: WindProfile end

"""
    PowerLaw(alpha = 1/7)

u(z) = u_r (z / z_r)^alpha, with one exponent for every hour (windpowerlib's `hellman`).
"""
struct PowerLaw <: WindProfile
    alpha::Float64
end
PowerLaw() = PowerLaw(1 / 7)

"""
    TwoHeightPowerLaw(; alpha_min = 0.0, alpha_max = 0.6, min_speed = 0.5)

A power law whose exponent is fitted each hour to the weather table's two wind speeds, `wind_speed` at the
reference height and `wind_speed_upper` at the upper height: alpha = ln(u_upper / u) / ln(z_upper / z). The exponent
is clamped to [`alpha_min`, `alpha_max`], and hours in which either wind speed is below `min_speed` m/s use 1/7.
These bounds are this package's choices, not values from the literature.
"""
Base.@kwdef struct TwoHeightPowerLaw <: WindProfile
    alpha_min::Float64 = 0.0
    alpha_max::Float64 = 0.6
    min_speed::Float64 = 0.5
end

"""
    LogLaw()

The neutral logarithmic profile, u(z) = u_r ln(z / z0) / ln(z_r / z0), with the site's `roughness_length` z0
(windpowerlib's `logarithmic_profile` with no obstacle height).
"""
struct LogLaw <: WindProfile end

"""
    MoninObukhov()

The logarithmic profile corrected for stability by Monin–Obukhov similarity theory:

    u(z) / u(z_r) = [ln(z / z0) - ψm(z / L) + ψm(z0 / L)] / [ln(z_r / z0) - ψm(z_r / L) + ψm(z0 / L)],

with the site's `roughness_length` z0 and the weather table's `obukhov_length` L (m; `Inf` for neutral). ψm is
Paulson's (1970, doi:10.1175/1520-0450(1970)009<0857:TMROWS>2.0.CO;2) for unstable air (L < 0) and Beljaars and
Holtslag's (1991, doi:10.1175/1520-0450(1991)030<0327:FPOLSF>2.0.CO;2) for stable air. Similarity theory holds in the
surface layer, which can be shallower than a hub at night, so this profile can be biased in stable hours.
"""
struct MoninObukhov <: WindProfile end

"""
    psi_m(zeta)

Integrated stability function for momentum at zeta = z / L: Paulson (1970) for zeta < 0, Beljaars and Holtslag
(1991; a = 1, b = 0.667, c = 5, d = 0.35) for zeta >= 0.
"""
function psi_m(ζ::Real)
    if ζ < 0
        x = (1 - 16ζ)^0.25
        return 2log((1 + x) / 2) + log((1 + x^2) / 2) - 2atan(x) + π / 2
    else
        a, b, c, d = 1.0, 0.667, 5.0, 0.35
        # -(a ζ + b (ζ - c/d) exp(-d ζ) + b c/d), rearranged so that it is exactly 0 at ζ = 0
        return -(a * ζ + b * ζ * exp(-d * ζ) - (b * c / d) * expm1(-d * ζ))
    end
end

"""
    hub_speed(profile, u, z_ref, z_hub; kwargs...)

Wind speed at `z_hub` (m) from `u` (m/s) at `z_ref` (m) for one hour. Keywords, as each profile needs them:
`u_upper` and `z_upper` (two heights), `z0` (roughness length, m), `L` (Obukhov length, m).
"""
hub_speed(::AtHubHeight, u, z_ref, z_hub; kw...) = u
hub_speed(p::PowerLaw, u, z_ref, z_hub; kw...) = u * (z_hub / z_ref)^p.alpha

function hub_speed(p::TwoHeightPowerLaw, u, z_ref, z_hub; u_upper, z_upper, kw...)
    α = if u < p.min_speed || u_upper < p.min_speed
        1 / 7
    else
        clamp(log(u_upper / u) / log(z_upper / z_ref), p.alpha_min, p.alpha_max)
    end
    return u * (z_hub / z_ref)^α
end

hub_speed(::LogLaw, u, z_ref, z_hub; z0, kw...) = u * log(z_hub / z0) / log(z_ref / z0)

function hub_speed(::MoninObukhov, u, z_ref, z_hub; z0, L, kw...)
    ψ0 = psi_m(z0 / L)
    return u * (log(z_hub / z0) - psi_m(z_hub / L) + ψ0) / (log(z_ref / z0) - psi_m(z_ref / L) + ψ0)
end
