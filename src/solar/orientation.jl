# Orientation of the modules: fixed, or on a single-axis tracker with backtracking.

"""
    projected_solar_zenith_angle(solar_zenith, solar_azimuth, axis_tilt, axis_azimuth)

The sun's zenith angle (degrees) projected on the plane perpendicular to a tracker's axis: the rotation that points a
tracker at the sun (pvlib's `shading.projected_solar_zenith_angle`; Anderson and Mikofski 2020, NREL/TP-5K00-76626).
"""
function projected_solar_zenith_angle(zenith, azimuth, axis_tilt, axis_azimuth)
    sx = sind(zenith) * sind(azimuth)
    sy = sind(zenith) * cosd(azimuth)
    sz = cosd(zenith)
    sx_prime = sx * cosd(axis_azimuth) - sy * sind(axis_azimuth)
    sz_prime = sx * sind(axis_azimuth) * sind(axis_tilt) + sy * sind(axis_tilt) * cosd(axis_azimuth) +
               sz * cosd(axis_tilt)
    return rad2deg(atan(sx_prime, sz_prime))
end

"""
    tracker_surface(theta, axis_tilt, axis_azimuth) -> (tilt, azimuth)

Tilt and azimuth (degrees) of a single-axis tracker's surface rotated `theta` degrees about its axis (pvlib's
`tracking.calc_surface_orientation`).
"""
function tracker_surface(θ, axis_tilt, axis_azimuth)
    tilt = rad2deg(acos(cosd(θ) * cosd(axis_tilt)))
    cA, sA = cosd(-axis_azimuth), sind(-axis_azimuth)
    cT, sT = cosd(-axis_tilt), sind(-axis_tilt)
    x = sA * sT * cosd(θ) + cA * sind(θ)
    y = sA * sind(θ) - cA * sT * cosd(θ)
    azimuth = tilt == 0.0 ? axis_azimuth - 90.0 : rad2deg(atan(x, y))
    return (tilt = tilt, azimuth = mod(azimuth, 360.0))
end

"""
    singleaxis(apparent_zenith, solar_azimuth; axis_tilt = 0, axis_azimuth = 180, max_angle = 45, backtrack = true,
               gcr = 0.3) -> (theta, tilt, azimuth, aoi)

Rotation, surface tilt and azimuth, and angle of incidence (degrees) of a single-axis tracker that follows the sun,
backtracking to avoid row-to-row shading on flat ground with ground coverage ratio `gcr` (pvlib's
`tracking.singleaxis` with `cross_axis_tilt = 0`). All `NaN` when the sun is below the horizon.
"""
function singleaxis(zenith, azimuth; axis_tilt = 0.0, axis_azimuth = 180.0, max_angle = 45.0, backtrack = true,
                    gcr = 0.3)
    zenith > 90 && return (theta = NaN, tilt = NaN, azimuth = NaN, aoi = NaN)
    ω = projected_solar_zenith_angle(zenith, azimuth, axis_tilt, axis_azimuth)
    θ = ω
    if backtrack
        temp = abs((1 / gcr) * cosd(ω))
        if temp < 1
            θ = ω + rad2deg(-sign(ω) * acos(temp))
        end
    end
    θ = clamp(θ, -max_angle, max_angle)
    s = tracker_surface(θ, axis_tilt, axis_azimuth)
    return (theta = θ, tilt = s.tilt, azimuth = s.azimuth, aoi = aoi(s.tilt, s.azimuth, zenith, azimuth))
end
