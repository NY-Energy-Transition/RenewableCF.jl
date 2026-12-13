# Irradiance: extraterrestrial, decomposition of GHI, transposition to the plane of the array, and reflection losses.
# Each function follows the pvlib function of the same name (pvlib 0.16.1), so that test/reference can check them.

"""
    extra_radiation(dayofyear; solar_constant = 1366.1)

Extraterrestrial normal irradiance (W/m^2) on day `dayofyear` (1 to 366), by Spencer's (1971) series for the Earth's
orbit (pvlib's `get_extra_radiation`, method `"spencer"`).
"""
function extra_radiation(doy::Integer; solar_constant = 1366.1)
    B = (2.0 * π / 365.0) * (doy - 1)
    return solar_constant * (1.00011 + 0.034221 * cos(B) + 0.00128 * sin(B) + 0.000719 * cos(2 * B) +
                             7.7e-05 * sin(2 * B))
end

"""
    erbs(ghi, zenith, dni_extra; min_cos_zenith = 0.065, max_zenith = 87.0) -> (dni, dhi)

Direct normal and diffuse horizontal irradiance from global horizontal irradiance `ghi` (W/m^2) and the true solar
`zenith` (degrees), by Erbs, Klein and Duffie's (1982, doi:10.1016/0038-092X(82)90302-4) diffuse fraction as a function
of the clearness index (pvlib's `erbs`). For zenith angles above `max_zenith`, all of `ghi` is diffuse.
"""
function erbs(ghi, zenith, dni_extra; min_cos_zenith = 0.065, max_zenith = 87.0)
    kt = ghi / (dni_extra * max(cosd(zenith), min_cos_zenith))
    kt = min(max(kt, 0.0), 1.0)
    df = if kt <= 0.22
        1 - 0.09 * kt
    elseif kt <= 0.8
        0.9511 - 0.1604 * kt + 4.388 * kt^2 - 16.638 * kt^3 + 12.336 * kt^4
    else
        0.165
    end
    dhi = df * ghi
    dni = (ghi - dhi) / cosd(zenith)
    if zenith > max_zenith || ghi < 0 || dni < 0
        return (dni = 0.0, dhi = ghi)
    end
    return (dni = dni, dhi = dhi)
end

"""
    aoi_projection(surface_tilt, surface_azimuth, solar_zenith, solar_azimuth)

Cosine of the angle of incidence of the sun's beam on a surface (all angles in degrees), clamped to [-1, 1].
"""
function aoi_projection(tilt, surface_azimuth, zenith, azimuth)
    p = cosd(tilt) * cosd(zenith) + sind(tilt) * sind(zenith) * cosd(azimuth - surface_azimuth)
    return clamp(p, -1.0, 1.0)
end

"""
    aoi(surface_tilt, surface_azimuth, solar_zenith, solar_azimuth)

Angle of incidence (degrees) of the sun's beam on a surface.
"""
aoi(tilt, surface_azimuth, zenith, azimuth) = rad2deg(acos(aoi_projection(tilt, surface_azimuth, zenith, azimuth)))

"""
    ground_diffuse(surface_tilt, ghi, albedo)

Irradiance (W/m^2) reflected from the ground onto a surface tilted `surface_tilt` degrees (isotropic reflection).
"""
ground_diffuse(tilt, ghi, albedo) = ghi * albedo * (1 - cos(deg2rad(tilt))) * 0.5

"""
    isotropic(surface_tilt, dhi)

Sky diffuse irradiance on a tilted surface (W/m^2) from an isotropic sky.
"""
isotropic(tilt, dhi) = dhi * (1 + cosd(tilt)) * 0.5

"""
    haydavies(surface_tilt, surface_azimuth, dhi, dni, dni_extra, solar_zenith, solar_azimuth)

Sky diffuse irradiance on a tilted surface (W/m^2) by Hay and Davies' (1980) model: an isotropic part and a
circumsolar part weighted by the anisotropy index dni / dni_extra (pvlib's `haydavies`).
"""
function haydavies(tilt, surface_azimuth, dhi, dni, dni_extra, zenith, azimuth)
    cos_tt = max(aoi_projection(tilt, surface_azimuth, zenith, azimuth), 0.0)
    Rb = cos_tt / max(cosd(zenith), 0.01745)
    AI = dni / dni_extra
    poa_isotropic = max(dhi * (1 - AI) * (0.5 * (1 + cosd(tilt))), 0.0)
    poa_circumsolar = max(dhi * (AI * Rb), 0.0)
    return poa_isotropic + poa_circumsolar
end

# Perez et al. (1990) coefficients, "allsitescomposite1990": rows are the eight sky-clearness bins, columns
# F11 F12 F13 F21 F22 F23.
const PEREZ_1990 = [
    -0.0080 0.5880 -0.0620 -0.0600 0.0720 -0.0220
    0.1300 0.6830 -0.1510 -0.0190 0.0660 -0.0290
    0.3300 0.4870 -0.2210 0.0550 -0.0640 -0.0260
    0.5680 0.1870 -0.2950 0.1090 -0.1520 -0.0140
    0.8730 -0.3920 -0.3620 0.2260 -0.4620 0.0010
    1.1320 -1.2370 -0.4120 0.2880 -0.8230 0.0560
    1.0600 -1.6000 -0.3590 0.2640 -1.1270 0.1310
    0.6780 -0.3270 -0.2500 0.1560 -1.3770 0.2510
]
const PEREZ_EPSILON_EDGES = [0.0, 1.065, 1.23, 1.5, 1.95, 2.8, 4.5, 6.2]

"""
    perez(surface_tilt, surface_azimuth, dhi, dni, dni_extra, solar_zenith, solar_azimuth, airmass)

Sky diffuse irradiance on a tilted surface (W/m^2) by Perez et al.'s (1990, doi:10.1016/0038-092X(90)90055-H) model
with their all-sites composite coefficients (pvlib's `perez` with `model = "allsitescomposite1990"`). `airmass` is the
relative air mass ([`relative_airmass`](@ref)); `NaN` air mass (sun below the horizon) gives 0.
"""
function perez(tilt, surface_azimuth, dhi, dni, dni_extra, zenith, azimuth, airmass)
    isnan(airmass) && return 0.0
    κ = 1.041
    z = deg2rad(zenith)
    Δ = dhi * airmass / dni_extra
    ε = ((dhi + dni) / dhi + κ * z^3) / (1 + κ * z^3)
    bin = isnan(ε) ? 0 : searchsortedlast(PEREZ_EPSILON_EDGES, ε)
    bin == 0 && return NaN
    c = @view PEREZ_1990[bin, :]
    F1 = max(c[1] + c[2] * Δ + c[3] * z, 0.0)
    F2 = c[4] + c[5] * Δ + c[6] * z
    A = max(aoi_projection(tilt, surface_azimuth, zenith, azimuth), 0.0)
    B = max(cosd(zenith), cosd(85))
    term1 = 0.5 * (1 - F1) * (1 + cosd(tilt))
    term2 = F1 * A / B
    term3 = F2 * sind(tilt)
    return max(dhi * (term1 + term2 + term3), 0.0)
end

"""
    relative_airmass(zenith)

Relative optical air mass at the apparent solar `zenith` (degrees) by Kasten and Young (1989,
doi:10.1364/AO.28.004735); `NaN` for a zenith above 90 degrees (pvlib's `get_relative_airmass`).
"""
function relative_airmass(zenith)
    zenith > 90 && return NaN
    return 1.0 / (cos(deg2rad(zenith)) + 0.50572 * ((6.07995 + (90 - zenith))^-1.6364))
end

"""
    iam_physical(aoi; n = 1.526, K = 4.0, L = 0.002)

Incidence angle modifier of a module's glass cover: the fraction of beam irradiance at angle of incidence `aoi`
(degrees) transmitted, relative to normal incidence, from Fresnel reflection (averaged over polarizations) and
absorption in glass of refractive index `n`, extinction coefficient `K` (1/m) and thickness `L` (m) (De Soto et al.
2006, doi:10.1016/j.solener.2005.06.010; pvlib's `iam.physical` without an anti-reflective coating).
"""
function iam_physical(aoi; n = 1.526, K = 4.0, L = 0.002)
    n1, n2 = 1.0, n
    costheta = max(0.0, cosd(aoi))
    sintheta = sqrt(1 - costheta^2)
    n1costheta1 = n1 * costheta
    n2costheta1 = n2 * costheta
    sintheta = n1 / n2 * sintheta
    costheta = sqrt(1 - sintheta^2)
    n1costheta2 = n1 * costheta
    n2costheta2 = n2 * costheta
    rho12_s = ((n1costheta1 - n2costheta2) / (n1costheta1 + n2costheta2))^2
    rho12_p = ((n1costheta2 - n2costheta1) / (n1costheta2 + n2costheta1))^2
    rho12_0 = ((n1 - n2) / (n1 + n2))^2
    tau_s = (1 - rho12_s) * exp(-K * L / costheta)
    tau_p = (1 - rho12_p) * exp(-K * L / costheta)
    tau_0 = (1 - rho12_0) * exp(-K * L)
    return (tau_s + tau_p) / 2 / tau_0
end
