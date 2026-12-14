# Air density at hub height, and the IEC 61400-12-1 density correction of a power curve.

const R_DRY = 287.05        # gas constant of dry air, J/(kg K)
const G0 = 9.80665          # standard gravity, m/s^2
const LAPSE_RATE = 0.0065   # standard atmosphere's temperature lapse rate, K/m
const RHO_STANDARD = 1.225  # density of the standard atmosphere at sea level, kg/m^3

"""
    air_density(temperature, pressure, z_hub; specific_humidity = 0.0, z_temperature = 2.0)

Air density (kg/m^3) at `z_hub` m above the ground, from `temperature` (K) at `z_temperature` m and surface
`pressure` (Pa). Temperature falls at the standard lapse rate (6.5 K/km) and pressure follows the hypsometric equation
with the layer's mean virtual temperature; `specific_humidity` (kg/kg) sets the virtual temperature,
T_v = T (1 + 0.608 q).
"""
function air_density(T, p, z_hub; specific_humidity = 0.0, z_temperature = 2.0)
    T_hub = T - LAPSE_RATE * (z_hub - z_temperature)
    virtual = 1 + 0.608 * specific_humidity
    T_ground = T + LAPSE_RATE * z_temperature
    p_hub = p * exp(-G0 * z_hub / (R_DRY * virtual * (T_ground + T_hub) / 2))
    return p_hub / (R_DRY * virtual * T_hub)
end

"""
    density_corrected_speed(u, rho)

The wind speed at which a power curve measured at the standard density (1.225 kg/m^3) gives a pitch-regulated
turbine's output at density `rho`: u (rho / 1.225)^(1/3), the normalization of IEC 61400-12-1.
"""
density_corrected_speed(u, ρ) = u * _density_factor(ρ)

_density_factor(ρ) = (ρ / RHO_STANDARD)^(1 / 3)
