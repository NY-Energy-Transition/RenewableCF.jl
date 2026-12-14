# Site table: one row per plant, with defaults by kind of plant.

"""
Kinds of plant the package models, the values of a site table's `kind` column.
"""
const KINDS = ("onshore_wind", "offshore_wind", "utility_pv", "distributed_pv")

const WIND_KINDS = ("onshore_wind", "offshore_wind")
const PV_KINDS = ("utility_pv", "distributed_pv")

# PVWatts' default losses (Dobos 2014, as in pvlib.pvsystem.pvwatts_losses): soiling 2 %, shading 3 %, snow 0 %,
# mismatch 2 %, wiring 2 %, connections 0.5 %, light-induced degradation 1.5 %, nameplate 1 %, age 0 %, availability 3 %.
const PVWATTS_LOSSES = 1 - prod(1 .- [2, 3, 0, 2, 2, 0.5, 1.5, 1, 0, 3] ./ 100)

# Defaults for each kind. A missing column or a missing value in a site table takes these. Sources are in the README.
const WIND_DEFAULTS = (
    onshore_wind = (turbine = "2020ATB_NREL_Reference_5.5MW_175", losses = 0.0),
    offshore_wind = (turbine = "2020ATB_NREL_Reference_15MW_240", losses = 0.0),
)
const PV_COMMON = (dc_ac_ratio = 1.1, inverter_efficiency = 0.96, gamma_pdc = -0.0037, losses = PVWATTS_LOSSES,
                   albedo = 0.25, transposition = "perez")
const PV_DEFAULTS = (
    utility_pv = (; PV_COMMON..., tracking = "single_axis", tilt = 0.0, azimuth = 180.0, max_angle = 45.0,
                  gcr = 0.3, backtrack = true),
    distributed_pv = (; PV_COMMON..., tracking = "fixed", tilt = 20.0, azimuth = 180.0, max_angle = 45.0,
                      gcr = 0.3, backtrack = true),
)

# Columns every kind can carry, with the default when they are absent: calibration terms (fit_wind and fit_pv fit
# them; calibrate_wind sets the wind terms from a fitted bias).
const CALIBRATION_DEFAULTS = (speed_scale = 1.0, speed_offset = 0.0, ghi_scale = 1.0)

"""
    site_table(sites) -> DataFrame

Check a table of sites and fill in defaults. `sites` is anything `DataFrame` accepts (for example a `CSV.File`). It
needs the columns `name` (unique), `kind` (one of [`KINDS`](@ref)), `latitude` and `longitude` (degrees north and
east). Optional columns, by kind, with their defaults when a column is absent or a value is missing:

- wind: `turbine` (a name from [`turbine_names`](@ref): `2020ATB_NREL_Reference_5.5MW_175` onshore,
  `2020ATB_NREL_Reference_15MW_240` offshore), `hub_height` (m; the turbine's own), `losses` (fraction; 0),
  `roughness_length` (m; needed only by the profiles that use it).
- PV: `tracking` (`"single_axis"` for utility PV, `"fixed"` for distributed PV), `tilt` (degrees from horizontal; the
  tracker axis tilt for single-axis tracking; 0 for utility PV, 20 for distributed PV), `azimuth` (degrees east of
  north; the axis azimuth for tracking; 180), `max_angle` (tracker rotation limit, degrees; 45), `gcr` (ground
  coverage ratio; 0.3), `backtrack` (true), `dc_ac_ratio` (1.1), `inverter_efficiency` (0.96), `gamma_pdc`
  (temperature coefficient of power, 1/°C; -0.0037), `losses` (DC losses, fraction; PVWatts' 0.1408), `albedo`
  (0.25), `transposition` (`"perez"`, `"haydavies"` or `"isotropic"`).
- every kind: `speed_scale` and `speed_offset` (wind; 1 and 0) and `ghi_scale` (PV; 1), the calibration terms, which
  [`fit_wind`](@ref) and [`fit_pv`](@ref) fit and [`calibrate_wind`](@ref) sets from a fitted bias.

Columns that don't apply to a row's kind are `missing` in that row. Other columns are kept; the fits read `capacity`,
`online_date` and `retirement_date` (see [`online_capacity`](@ref)).
"""
function site_table(sites)
    df = DataFrame(sites; copycols = true)
    for c in ("name", "kind", "latitude", "longitude")
        c in names(df) || throw(ArgumentError("site table has no column $c"))
    end
    df.name = string.(df.name)
    df.kind = string.(df.kind)
    allunique(df.name) || throw(ArgumentError("site names must be unique"))
    bad = setdiff(unique(df.kind), KINDS)
    isempty(bad) || throw(ArgumentError("unknown kind(s) $(join(bad, ", ")); kinds are $(join(KINDS, ", "))"))
    all(x -> -90 <= x <= 90, df.latitude) || throw(ArgumentError("latitude outside [-90, 90]"))

    _fill!(df, :turbine, String, r -> r.kind in WIND_KINDS ? WIND_DEFAULTS[Symbol(r.kind)].turbine : missing)
    _fill!(df, :hub_height, Float64, r -> r.kind in WIND_KINDS ? _turbine_hub_height(r.turbine) : missing)
    _fill!(df, :roughness_length, Float64, r -> missing)
    for key in (:tracking, :transposition)
        _fill!(df, key, String, r -> r.kind in PV_KINDS ? PV_DEFAULTS[Symbol(r.kind)][key] : missing)
    end
    for key in (:tilt, :azimuth, :max_angle, :gcr, :dc_ac_ratio, :inverter_efficiency, :gamma_pdc, :albedo)
        _fill!(df, key, Float64, r -> r.kind in PV_KINDS ? Float64(PV_DEFAULTS[Symbol(r.kind)][key]) : missing)
    end
    _fill!(df, :backtrack, Bool, r -> r.kind in PV_KINDS ? PV_DEFAULTS[Symbol(r.kind)].backtrack : missing)
    _fill!(df, :losses, Float64,
           r -> r.kind in WIND_KINDS ? WIND_DEFAULTS[Symbol(r.kind)].losses : PV_DEFAULTS[Symbol(r.kind)].losses)
    for (key, value) in pairs(CALIBRATION_DEFAULTS)
        _fill!(df, key, Float64, r -> value)
    end

    for r in eachrow(df)
        if r.kind in WIND_KINDS
            ismissing(r.hub_height) &&
                throw(ArgumentError("site $(r.name): turbine $(r.turbine) has no hub height; give hub_height"))
            r.hub_height > 0 || throw(ArgumentError("site $(r.name): hub_height must be positive"))
        else
            r.tracking in ("single_axis", "fixed") ||
                throw(ArgumentError("site $(r.name): tracking must be \"single_axis\" or \"fixed\""))
            r.transposition in ("perez", "haydavies", "isotropic") ||
                throw(ArgumentError("site $(r.name): transposition must be \"perez\", \"haydavies\" or \"isotropic\""))
            0 < r.gcr < 1 || throw(ArgumentError("site $(r.name): gcr must be in (0, 1)"))
        end
        0 <= r.losses < 1 || throw(ArgumentError("site $(r.name): losses must be in [0, 1)"))
    end
    return df
end

function _turbine_hub_height(name)
    h = turbine_curve(name).hub_height  # throws for an unknown turbine
    return isnan(h) ? missing : h
end

# Add column `key` filled with `default(row)` where it is absent or missing; convert to Union{T, Missing}.
function _fill!(df, key::Symbol, ::Type{T}, default) where {T}
    if !(String(key) in names(df))
        df[!, key] = Vector{Union{T, Missing}}(missing, nrow(df))
    else
        df[!, key] = convert(Vector{Union{T, Missing}}, df[!, key])
    end
    col = df[!, key]
    for (i, r) in enumerate(eachrow(df))
        if ismissing(col[i])
            col[i] = default(r)
        end
    end
    return df
end
