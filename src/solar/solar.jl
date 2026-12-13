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

Each hour: GHI times the site's `ghi_scale` (calibration); the sun's position ([`sun_position`](@ref)); DNI and DHI;
the orientation of the modules (fixed at the site's `tilt` and `azimuth`, or a single-axis tracker,
[`singleaxis`](@ref)); plane-of-array irradiance from the beam, the sky (by the site's `transposition`: [`perez`](@ref),
[`haydavies`](@ref) or [`isotropic`](@ref)) and the ground ([`ground_diffuse`](@ref)); reflection losses on the beam
([`iam_physical`](@ref)); cell temperature ([`faiman`](@ref)); DC output of an array `dc_ac_ratio` times the AC rating
([`pvwatts_dc`](@ref)) less the site's `losses`; and the inverter ([`pvwatts_inverter`](@ref)), which clips at the AC
rating. Hours with the sun below the horizon give 0.
"""
function solar_capacity_factor(site, w; sun_offset::Period = Minute(0))
    site.kind in PV_KINDS || throw(ArgumentError("site $(site.name) is not a PV plant"))
    times = DateTime.(getproperty(w, :time))
    sun = sun_position(site.latitude, site.longitude, times; offset = sun_offset)
    ghi = _column(w, :ghi) .* site.ghi_scale
    dni = _has(w, :dni) ? _column(w, :dni) .* site.ghi_scale : nothing
    dhi = _has(w, :dhi) ? _column(w, :dhi) .* site.ghi_scale : nothing
    doy = dayofyear.(times .+ sun_offset)
    return pv_output(site, ghi, _column(w, :temperature) .- 273.15, _column(w, :wind_speed), doy, sun.zenith,
                     sun.apparent_zenith, sun.azimuth; dni = dni, dhi = dhi)
end

"""
    pv_output(site, ghi, temp_air, wind_speed, dayofyear, zenith, apparent_zenith, azimuth; dni = nothing,
              dhi = nothing) -> Vector{Float64}

The steps of [`solar_capacity_factor`](@ref) after the sun's position, for given positions (degrees) and air
temperature in °C. Exposed so that the tests can feed it pvlib's solar positions.
"""
function pv_output(site, ghi, temp_air, wind_speed, doy, zenith, apparent_zenith, azimuth; dni = nothing,
                   dhi = nothing)
    n = length(ghi)
    out = zeros(n)
    tracking = site.tracking == "single_axis"
    for i in 1:n
        if isnan(ghi[i])
            out[i] = NaN
            continue
        elseif apparent_zenith[i] > 90 || ghi[i] <= 0
            continue  # night, or no irradiance: 0
        end
        dni_extra = extra_radiation(doy[i])
        b, d = if dni === nothing
            e = erbs(ghi[i], zenith[i], dni_extra)
            (e.dni, e.dhi)
        else
            (dni[i], dhi[i])
        end
        tilt, surf_az, angle = if tracking
            t = singleaxis(apparent_zenith[i], azimuth[i]; axis_tilt = site.tilt, axis_azimuth = site.azimuth,
                           max_angle = site.max_angle, backtrack = site.backtrack, gcr = site.gcr)
            (t.tilt, t.azimuth, t.aoi)
        else
            (site.tilt, site.azimuth, aoi(site.tilt, site.azimuth, apparent_zenith[i], azimuth[i]))
        end
        beam = max(b * aoi_projection(tilt, surf_az, apparent_zenith[i], azimuth[i]), 0.0)
        sky = if site.transposition == "perez"
            perez(tilt, surf_az, d, b, dni_extra, apparent_zenith[i], azimuth[i],
                  relative_airmass(apparent_zenith[i]))
        elseif site.transposition == "haydavies"
            haydavies(tilt, surf_az, d, b, dni_extra, apparent_zenith[i], azimuth[i])
        else
            isotropic(tilt, d)
        end
        ground = ground_diffuse(tilt, ghi[i], site.albedo)
        effective = beam * iam_physical(angle) + sky + ground
        t_cell = faiman(beam + sky + ground, temp_air[i], wind_speed[i])
        pdc = pvwatts_dc(effective, t_cell, site.dc_ac_ratio, site.gamma_pdc) * (1 - site.losses)
        out[i] = pvwatts_inverter(pdc, 1 / site.inverter_efficiency; eta_inv_nom = site.inverter_efficiency)
    end
    return out
end
