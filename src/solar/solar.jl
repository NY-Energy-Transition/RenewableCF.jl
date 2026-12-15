# Hourly capacity factors of a PV plant.

"""
    sun_position(latitude, longitude, times; offset = Minute(0)) -> (zenith, apparent_zenith, azimuth)

The sun's true and apparent (refraction-corrected) zenith and its azimuth (degrees east of north) at `times` (UTC) plus
`offset`, by NREL's Solar Position Algorithm (Reda and Andreas 2004, doi:10.1016/j.solener.2003.12.003) in
SolarPosition.jl, with pvlib's defaults (ΔT = 67 s, 101325 Pa, 12 °C).
"""
function sun_position(latitude, longitude, times::AbstractVector{DateTime}; offset::Period = Minute(0))
    pos = solar_position(Observer(Float64(latitude), Float64(longitude), 0.0), times .+ offset, SPA())
    return (zenith = collect(pos.zenith), apparent_zenith = collect(pos.apparent_zenith),
            azimuth = collect(pos.azimuth))
end

"""
    solar_capacity_factor(site, weather; sun_offset = Minute(0)) -> Vector{Float64}

Hourly capacity factors (AC output over AC rating) of the PV plant `site` (a row of [`site_table`](@ref)) from
`weather`, a table with one row per hour and these columns:

- `time` (`DateTime`, UTC);
- `ghi`: global horizontal irradiance (W/m^2);
- `temperature`: air temperature (K);
- `wind_speed` (m/s), for the module's cooling;
- `dni` and `dhi` (W/m^2), if the dataset has them; otherwise they come from `ghi` by [`erbs`](@ref).

`sun_offset` shifts the time at which the sun's position is computed: `Minute(0)` for irradiance at the time stamp (an
instantaneous value), `Minute(-30)` for a mean over the hour ending at the time stamp.

Each hour: GHI times the site's `ghi_scale` (the calibration, which [`fit_pv`](@ref) fits); the sun's position
([`sun_position`](@ref)); DNI and DHI; the orientation of the modules (fixed at the site's `tilt` and `azimuth`, or a
single-axis tracker, [`singleaxis`](@ref)); plane-of-array irradiance from the beam, the sky (by the site's
`transposition`: [`perez`](@ref), [`haydavies`](@ref) or [`isotropic`](@ref)) and the ground ([`ground_diffuse`](@ref));
reflection losses on the beam ([`iam_physical`](@ref)); cell temperature ([`faiman`](@ref)); DC output of an array
`dc_ac_ratio` times the AC rating ([`pvwatts_dc`](@ref)) less the site's `losses`; and the inverter
([`pvwatts_inverter`](@ref)), which clips at the AC rating. Hours with the sun below the horizon give 0.
"""
function solar_capacity_factor(site, w; sun_offset::Period = Minute(0))
    h = _pv_hours(site, w; sun_offset = sun_offset)
    s = Float64(site.ghi_scale)
    return [_pv_cf(h, i, s) for i in eachindex(h.ghi)]
end

"""
    pv_output(site, ghi, temp_air, wind_speed, dayofyear, zenith, apparent_zenith, azimuth; dni = nothing,
              dhi = nothing) -> Vector{Float64}

The steps of [`solar_capacity_factor`](@ref) after the sun's position, for given positions (degrees) and air
temperature in °C. Exposed so that the tests can feed it pvlib's solar positions.
"""
function pv_output(site, ghi, temp_air, wind_speed, doy, zenith, apparent_zenith, azimuth; dni = nothing,
                   dhi = nothing)
    h = _pv_hours(site, ghi, temp_air, wind_speed, doy, zenith, apparent_zenith, azimuth; dni = dni, dhi = dhi)
    return [_pv_cf(h, i, 1.0) for i in eachindex(h.ghi)]
end

# The steps of solar_capacity_factor that don't depend on the calibration, computed once for every hour: the sun's
# position and the extraterrestrial irradiance; the modules' tilt, azimuth and angle of incidence; the projection of
# the beam on the modules; the reflection losses; and the air mass. Irradiance is kept unscaled. A fit of ghi_scale
# reapplies only _pv_cf.
struct _PVHours
    transposition::Symbol
    albedo::Float64
    dc_ac_ratio::Float64
    gamma_pdc::Float64
    losses::Float64
    inverter_efficiency::Float64
    ghi::Vector{Float64}
    dni::Union{Nothing, Vector{Float64}}
    dhi::Union{Nothing, Vector{Float64}}
    temp_air::Vector{Float64}
    wind_speed::Vector{Float64}
    zenith::Vector{Float64}
    apparent_zenith::Vector{Float64}
    azimuth::Vector{Float64}
    dni_extra::Vector{Float64}
    tilt::Vector{Float64}
    surface_azimuth::Vector{Float64}
    aoi::Vector{Float64}
    projection::Vector{Float64}
    iam::Vector{Float64}
    airmass::Vector{Float64}
end

function _pv_hours(site, w; sun_offset::Period = Minute(0))
    site.kind in PV_KINDS || throw(ArgumentError("site $(site.name) is not a PV plant"))
    times = DateTime.(getproperty(w, :time))
    sun = sun_position(site.latitude, site.longitude, times; offset = sun_offset)
    dni = _has(w, :dni) ? _column(w, :dni) : nothing
    dhi = _has(w, :dhi) ? _column(w, :dhi) : nothing
    doy = dayofyear.(times .+ sun_offset)
    return _pv_hours(site, _column(w, :ghi), _column(w, :temperature) .- 273.15, _column(w, :wind_speed), doy,
                     sun.zenith, sun.apparent_zenith, sun.azimuth; dni = dni, dhi = dhi)
end

function _pv_hours(site, ghi, temp_air, wind_speed, doy, zenith, apparent_zenith, azimuth; dni = nothing,
                   dhi = nothing)
    n = length(ghi)
    tracking = site.tracking == "single_axis"
    dni_extra, tilt, surface_azimuth, angle, projection, iam, airmass = (fill(NaN, n) for _ in 1:7)
    for i in 1:n
        apparent_zenith[i] > 90 && continue  # night: _pv_cf gives 0 without these
        dni_extra[i] = extra_radiation(doy[i])
        tilt[i], surface_azimuth[i], angle[i] = if tracking
            t = singleaxis(apparent_zenith[i], azimuth[i]; axis_tilt = site.tilt, axis_azimuth = site.azimuth,
                           max_angle = site.max_angle, backtrack = site.backtrack, gcr = site.gcr)
            (t.tilt, t.azimuth, t.aoi)
        else
            (site.tilt, site.azimuth, aoi(site.tilt, site.azimuth, apparent_zenith[i], azimuth[i]))
        end
        projection[i] = aoi_projection(tilt[i], surface_azimuth[i], apparent_zenith[i], azimuth[i])
        iam[i] = iam_physical(angle[i])
        airmass[i] = relative_airmass(apparent_zenith[i])
    end
    f(x) = x === nothing ? nothing : Vector{Float64}(x)
    return _PVHours(Symbol(site.transposition), site.albedo, site.dc_ac_ratio, site.gamma_pdc, site.losses,
                    site.inverter_efficiency, f(ghi), f(dni), f(dhi), f(temp_air), f(wind_speed), f(zenith),
                    f(apparent_zenith), f(azimuth), dni_extra, tilt, surface_azimuth, angle, projection, iam, airmass)
end

# AC output over AC rating in hour i, with GHI (and DNI and DHI, if given) times ghi_scale s, and DC losses `losses`
# (the site's, by default).
_pv_cf(h::_PVHours, i::Integer, s::Float64) = _pv_cf(h, i, s, h.losses)

function _pv_cf(h::_PVHours, i::Integer, s::Float64, losses::Float64)
    ghi = h.ghi[i] * s
    if isnan(ghi)
        return NaN
    elseif h.apparent_zenith[i] > 90 || ghi <= 0
        return 0.0  # night, or no irradiance
    end
    dni_extra = h.dni_extra[i]
    b, d = if h.dni === nothing
        e = erbs(ghi, h.zenith[i], dni_extra)
        (e.dni, e.dhi)
    else
        (h.dni[i] * s, h.dhi[i] * s)
    end
    tilt, surf_az, zen, az = h.tilt[i], h.surface_azimuth[i], h.apparent_zenith[i], h.azimuth[i]
    beam = max(b * h.projection[i], 0.0)
    sky = if h.transposition === :perez
        perez(tilt, surf_az, d, b, dni_extra, zen, az, h.airmass[i])
    elseif h.transposition === :haydavies
        haydavies(tilt, surf_az, d, b, dni_extra, zen, az)
    else
        isotropic(tilt, d)
    end
    ground = ground_diffuse(tilt, ghi, h.albedo)
    effective = beam * h.iam[i] + sky + ground
    t_cell = faiman(beam + sky + ground, h.temp_air[i], h.wind_speed[i])
    pdc = pvwatts_dc(effective, t_cell, h.dc_ac_ratio, h.gamma_pdc) * (1 - losses)
    return pvwatts_inverter(pdc, 1 / h.inverter_efficiency; eta_inv_nom = h.inverter_efficiency)
end
