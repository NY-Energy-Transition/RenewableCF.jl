# Cell temperature by Faiman (2008); DC output and inverter as in PVWatts version 5 (Dobos 2014, NREL/TP-6A20-62641).

"""
    faiman(poa_global, temp_air, wind_speed; u0 = 25.0, u1 = 6.84)

Module temperature (°C) from plane-of-array irradiance (W/m^2), air temperature (°C) and wind speed (m/s), by Faiman's
(2008, doi:10.1002/pip.813) heat-loss model with pvlib's default coefficients (pvlib's `temperature.faiman`).
"""
faiman(poa_global, temp_air, wind_speed; u0 = 25.0, u1 = 6.84) = temp_air + poa_global / (u0 + u1 * wind_speed)

"""
    pvwatts_dc(effective_irradiance, temp_cell, pdc0, gamma_pdc; temp_ref = 25.0)

DC power of an array of DC rating `pdc0` (same units as the result) by PVWatts' linear model (pvlib's
`pvsystem.pvwatts_dc`).
"""
function pvwatts_dc(effective_irradiance, temp_cell, pdc0, gamma_pdc; temp_ref = 25.0)
    return effective_irradiance * 0.001 * pdc0 * (1 + gamma_pdc * (temp_cell - temp_ref))
end

"""
    pvwatts_inverter(pdc, pdc0; eta_inv_nom = 0.96, eta_inv_ref = 0.9637)

AC power from DC power `pdc` through an inverter with DC input rating `pdc0` (its AC rating is `eta_inv_nom * pdc0`),
by PVWatts' part-load efficiency curve, clipped to [0, AC rating] (pvlib's `inverter.pvwatts`).
"""
function pvwatts_inverter(pdc, pdc0; eta_inv_nom = 0.96, eta_inv_ref = 0.9637)
    pac0 = eta_inv_nom * pdc0
    ζ = pdc / pdc0
    eta = eta_inv_nom / eta_inv_ref * (-0.0162 * ζ - (pdc == 0 ? 0.0 : 0.0059 / ζ) + 0.9858)
    return max(0.0, min(pac0, eta * pdc))
end
