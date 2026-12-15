# Fitting the calibration terms (speed_scale and speed_offset for wind, ghi_scale for PV) to the observed generation of
# a fleet of plants.

# Staffell and Pfenninger (2016, doi:10.1016/j.energy.2016.08.068), eq. 6: speed_scale = 0.6 epsilon + 0.2.
const SCALE_SLOPE = 0.6
const SCALE_INTERCEPT = 0.2
# The search for a site's speed_offset steps up from 0 by OFFSET_STEP m/s to OFFSET_MAX m/s to bracket it.
const OFFSET_STEP = 1.0
const OFFSET_MAX = 30.0
# The search for ghi_scale doubles its upper bound from 1 up to GHI_SCALE_MAX.
const GHI_SCALE_MAX = 16.0

"""
    online_capacity(sites, times) -> DataFrame

Capacity online (MW) at each of `times` for every site in `sites`, from the site table's columns `capacity` (MW) and,
if present, `online_date` and `retirement_date` (`Date` or `DateTime`, UTC). A site counts from its `online_date`
(from the start, if the column or the value is missing) up to but not including its `retirement_date` (to the end, if
missing). `capacity` is the rating that the site's capacity factors are relative to: the nameplate of a wind plant,
the AC rating of a PV plant.

Returns a `DataFrame` with `time` and one column per site, named by `name`: the form that [`fit_wind`](@ref) and
[`fit_pv`](@ref) take as `capacity`.
"""
function online_capacity(sites, times::AbstractVector)
    t = DateTime.(times)
    out = DataFrame(time = t)
    for s in eachrow(sites)
        out[!, s.name] = _online(s, t)
    end
    return out
end

function _online(s, times)
    _has(s, :capacity) || throw(ArgumentError("site table has no capacity column; give one, or give `capacity`"))
    c = s.capacity
    (ismissing(c) || !(c >= 0)) && throw(ArgumentError("site $(s.name): capacity must be a number >= 0"))
    on = _date(s, :online_date, typemin(DateTime))
    off = _date(s, :retirement_date, typemax(DateTime))
    return [on <= t < off ? Float64(c) : 0.0 for t in times]
end

_date(s, c::Symbol, default) = _has(s, c) && !ismissing(getproperty(s, c)) ? DateTime(getproperty(s, c)) : default

"""
    fit_wind(sites, weather, observed; capacity = nothing, method = :energy, profile, wind_height,
             upper_height = nothing, density = true, smoothing = true, scale_bounds = (0.2, 2.0),
             offset_bounds = (-5.0, 5.0)) -> NamedTuple

Fit the calibration u' = max(a u + b, 0) of hub-height wind speed u (a is `speed_scale`, b is `speed_offset`, m/s)
for a fleet of wind plants to the fleet's observed generation.

- `sites`: the fleet, from [`site_table`](@ref), all of one kind.
- `weather`: each site's weather table by `name`, as [`capacity_factors`](@ref) takes it. The keywords `profile`,
  `wind_height`, `upper_height`, `density` and `smoothing` are those of [`wind_capacity_factor`](@ref).
- `observed`: observed generation, hourly, monthly or annual; see below.
- `capacity`: the capacity online (MW) in each hour, a table like [`online_capacity`](@ref)'s. With `nothing`,
  `online_capacity` builds it from the site table's `capacity`, `online_date` and `retirement_date`.

`observed` is a table with `generation` and one of these columns, which sets its periods:
- `time` (`DateTime`, UTC, on the weather's time stamps), with `generation` in MW, the mean over the hour;
- `month` (a `Date` or `DateTime` in the month; months are UTC calendar months), with `generation` in MWh;
- `year` (an integer; years are UTC calendar years), with `generation` in MWh.

An optional `site` column says which sites a row's generation covers: a site's `name`, a vector of names, or `missing`
for the whole fleet (the default without the column). A table can mix rows for single plants, groups of plants and the
whole fleet, and rows can overlap: an hour that falls in two rows counts in each.

The simulated generation of a row is the sum, over the hours of its period and the sites it covers, of capacity online
times capacity factor. The fit uses the rows whose period lies in the weather. For a month or a year, the weather must
cover every hour of it; partly covered months and years are left out, with a warning. Weather with 29 February dropped
therefore loses the February of each leap year from a monthly table, and each leap year from an annual one. The fit also
leaves out rows whose generation is missing or `NaN`, and rows with missing weather at a site that the row covers and
that is online. An hourly table can have gaps: hours without a row are not used. The fit starts from uncorrected speeds,
whatever the site table's calibration terms are.

`method = :energy` is Staffell and Pfenninger's correction (2016, doi:10.1016/j.energy.2016.08.068, section 3.2):

1. The bias ε is the ratio of the observed to the simulated generation summed over the fitted rows (their eq. 2).
2. a = 0.6 ε + 0.2 for every site (their eq. 6).
3. Each site's b is the one for which its generation from the corrected speeds (their eq. 5) is ε times its uncorrected
   generation (their eq. 4), both summed over the hours of the rows that cover the site, with each hour weighted by the
   capacity online. It is found by bisection. A site with no capacity online in those hours gets `NaN`.

The corrected generation, summed over the fitted rows, then equals the observed generation. To correct other sites
(new sites, or the fleet's sites with other turbines) for the same bias, pass ε to [`calibrate_wind`](@ref).

`method = :least_squares` fits one a and one b for the whole fleet that minimize the sum of squared differences
between the observed and simulated generation of the rows, one of the alternatives that Staffell and Pfenninger mention
but don't use (section 3.2). It needs an hourly `observed`. It searches for a in `scale_bounds`, and for b in
`offset_bounds` at each trial value of a, by golden-section search, which assumes that the sum of squares has a single
minimum in each interval. It warns if a or b ends at a bound.

Returns a named tuple with fields:
- `method`;
- `epsilon`: ε, the observed generation over the uncorrected simulated generation;
- `speed_scale`: a;
- `speed_offset`: b for each site, in the order of `sites`;
- `series`: a `DataFrame` with a row for each fitted row of `observed`: its `time`, `month` or `year`, its `site` (if
  `observed` has one), and its `observed`, `uncorrected` and `corrected` generation (MW or MWh).
"""
function fit_wind(sites, weather::AbstractDict, observed; capacity = nothing, method::Symbol = :energy,
                  profile::WindProfile, wind_height::Real, upper_height = nothing, density::Bool = true,
                  smoothing::Bool = true, scale_bounds = (0.2, 2.0), offset_bounds = (-5.0, 5.0))
    method in (:energy, :least_squares) ||
        throw(ArgumentError("method must be :energy or :least_squares, not :$method"))
    prepare(s, w) = _wind_hours(s, w; profile = profile, wind_height = wind_height, upper_height = upper_height,
                                density = density, smoothing = smoothing)
    f = _fleet(prepare, sites, weather, observed, capacity, WIND_KINDS, (1.0, 0.0))
    if method === :least_squares && f.label !== :time
        throw(ArgumentError("method = :least_squares needs an hourly observed series"))
    end
    uncorrected = _series(f, (1.0, 0.0))
    ε = _bias(f, uncorrected)
    if method === :energy
        a = SCALE_SLOPE * ε + SCALE_INTERCEPT
        b = [isempty(f.hour[i]) ? NaN : _offset(f.inputs[i], f.hour[i], f.capacity[i], a, ε)
             for i in eachindex(f.inputs)]
        θ = [(a, bi) for bi in b]
    else
        a, b1 = _least_squares(f, Float64.(scale_bounds), Float64.(offset_bounds))
        b = fill(b1, length(f.inputs))
        θ = (a, b1)
    end
    return (method = method, epsilon = ε, speed_scale = a, speed_offset = b,
            series = _series_table(f, uncorrected, _series(f, θ)))
end

"""
    calibrate_wind(sites, weather, epsilon; profile, wind_height, upper_height = nothing, density = true,
                   smoothing = true) -> DataFrame

Apply Staffell and Pfenninger's (2016, doi:10.1016/j.energy.2016.08.068, section 3.2) correction for the bias
`epsilon` (the observed over the simulated generation; the `epsilon` of [`fit_wind`](@ref)) to every wind site in
`sites` (from [`site_table`](@ref)). Returns a copy of `sites` in which each wind site has `speed_scale`
a = 0.6 epsilon + 0.2 (their eq. 6) and its own `speed_offset` b: the one for which the site's mean capacity factor
from the corrected speeds (their eq. 5), over the hours of its weather table, is `epsilon` times its uncorrected mean
capacity factor (their eq. 4). b is found by bisection, and depends on the site's turbine and distribution of wind
speeds. Rows of other kinds are copied unchanged.

`weather` is as in [`capacity_factors`](@ref), and the keywords are those of [`wind_capacity_factor`](@ref). Since b
depends on the hours it is computed over, call `calibrate_wind` once on the whole weather record rather than year by
year. Hours with missing weather are left out.
"""
function calibrate_wind(sites, weather::AbstractDict, epsilon::Real; profile::WindProfile, wind_height::Real,
                        upper_height = nothing, density::Bool = true, smoothing::Bool = true)
    epsilon > 0 || throw(ArgumentError("epsilon must be positive"))
    ε = Float64(epsilon)
    a = SCALE_SLOPE * ε + SCALE_INTERCEPT
    out = copy(sites)
    for (k, s) in enumerate(eachrow(out))
        s.kind in WIND_KINDS || continue
        haskey(weather, s.name) || throw(ArgumentError("no weather for $(s.name)"))
        h = _wind_hours(s, weather[s.name]; profile = profile, wind_height = wind_height, upper_height = upper_height,
                        density = density, smoothing = smoothing)
        hours = filter(i -> !isnan(_wind_cf(h, i, 1.0, 0.0)), eachindex(h.speed))
        isempty(hours) && throw(ArgumentError("site $(s.name) has no hours with weather"))
        out.speed_scale[k] = a
        out.speed_offset[k] = _offset(h, hours, ones(length(hours)), a, ε)
    end
    return out
end

"""
    fit_pv(sites, weather, observed; capacity = nothing, sun_offset = Minute(0)) -> NamedTuple

Fit `ghi_scale` for a fleet of PV plants (all of one kind) to the fleet's observed generation: the scale of
irradiance (GHI, and DNI and DHI if the weather has them) for which the fleet's simulated generation, summed over the
fitted rows, equals the observed generation, found by bisection. `sites`, `weather`, `observed` and `capacity` are
as in [`fit_wind`](@ref), and rows are chosen the same way; `sun_offset` is that of
[`solar_capacity_factor`](@ref). `capacity` is the AC rating online. The fit starts from unscaled irradiance, whatever
the site table's `ghi_scale` is.

Pfenninger and Staffell (2016, doi:10.1016/j.energy.2016.08.060, section 3.4) correct for bias by multiplying the
simulated output by a factor. This fit scales the irradiance instead, so that the correction acts on the weather, as
the wind correction does, and output stays within the inverter's rating. On the assumption that the bias lies in the
irradiance, the fitted `ghi_scale` also applies to plants with other orientations and inverter ratios.

Returns a named tuple with fields `epsilon` (the observed over the uncorrected simulated generation: a multiplicative
factor like Pfenninger and Staffell's, estimated here from the fleet's own generation), `ghi_scale` and `series` (as
in [`fit_wind`](@ref)).
"""
function fit_pv(sites, weather::AbstractDict, observed; capacity = nothing, sun_offset::Period = Minute(0))
    f = _fleet((s, w) -> _pv_hours(s, w; sun_offset = sun_offset), sites, weather, observed, capacity, PV_KINDS, 1.0)
    uncorrected = _series(f, 1.0)
    ε = _bias(f, uncorrected)
    target = sum(f.observed)
    energy(s) = sum(_series(f, s))
    hi = 1.0
    while energy(hi) < target
        hi *= 2
        hi > GHI_SCALE_MAX && throw(ArgumentError("the fleet doesn't produce the observed generation at any " *
                                                  "ghi_scale up to $GHI_SCALE_MAX"))
    end
    s = _bisect(energy, target, 0.0, hi; tol = 1e-9)
    return (epsilon = ε, ghi_scale = s, series = _series_table(f, uncorrected, _series(f, s)))
end

"""
    fit_pv_losses(sites, weather, observed; capacity = nothing, sun_offset = Minute(0)) -> NamedTuple

Fit one DC loss (the site table's `losses`, a fraction of DC output) for a fleet of PV plants (all of one kind) to the
fleet's observed generation: the loss for which the fleet's simulated generation, summed over the fitted rows, equals
the observed generation, found by bisection in [0, 1). The arguments are as in [`fit_pv`](@ref). Irradiance is taken
as the weather gives it, without the site table's `ghi_scale` (a warning says so if a site's isn't 1): this fit is for
weather whose irradiance has been corrected already (for instance by [`correct_ghi`](@ref)), and it puts the
remaining bias in the plants rather than in the weather. For hour means stamped at the end of the hour, as
`correct_ghi` takes them, give `sun_offset = Minute(-30)`. The fitted loss replaces each site's own.

Returns a named tuple with fields `epsilon` (the observed over the simulated generation with each site's own `losses`),
`losses` and `series` (as in [`fit_wind`](@ref), with `uncorrected` the generation with each site's own `losses`).
Throws if no loss in [0, 1) gives the observed generation.
"""
function fit_pv_losses(sites, weather::AbstractDict, observed; capacity = nothing, sun_offset::Period = Minute(0))
    _has(sites, :ghi_scale) && any(x -> !ismissing(x) && x != 1, sites.ghi_scale) &&
        @warn "fit_pv_losses ignores the site table's ghi_scale; capacity_factors applies it, so set it to 1"
    f = _fleet((s, w) -> _pv_hours(s, w; sun_offset = sun_offset), sites, weather, observed, capacity, PV_KINDS, 1.0)
    uncorrected = _series(f, 1.0)
    ε = _bias(f, uncorrected)
    target = sum(f.observed)
    energy(keep) = sum(_series(f, _Derate(keep)))  # keep = 1 - losses: energy rises with it
    energy(1.0) >= target || throw(ArgumentError("the fleet produces less than the observed generation with no DC " *
                                                 "losses (observed over simulated: $(target / energy(1.0)))"))
    keep = _bisect(energy, target, 0.0, 1.0; tol = 1e-9)
    return (epsilon = ε, losses = 1 - keep, series = _series_table(f, uncorrected, _series(f, _Derate(keep))))
end

# DC output kept after losses (1 - losses), for a fit of the losses
struct _Derate
    keep::Float64
end

# A fleet over the fitted rows: each site's calibration-free inputs over the hours used, and, for each site, the
# hours in which it is online in a row that covers it, the row each falls in, and its capacity online.
struct _Fleet{T}
    inputs::Vector{T}
    hour::Vector{Vector{Int}}
    period::Vector{Vector{Int}}
    capacity::Vector{Vector{Float64}}
    observed::Vector{Float64}
    labels::Vector
    label::Symbol
    site::Union{Nothing, Vector}
end

function _fleet(prepare, sites, weather, observed, capacity, kinds, θ0)
    isempty(sites.name) && throw(ArgumentError("no sites"))
    k = unique(sites.kind)
    length(k) == 1 && only(k) in kinds ||
        throw(ArgumentError("a fleet is one kind of plant, one of $(join(kinds, ", ")); sites have $(join(k, ", "))"))
    missing_weather = setdiff(sites.name, keys(weather))
    isempty(missing_weather) || throw(ArgumentError("no weather for $(join(missing_weather, ", "))"))
    times = DateTime.(getproperty(weather[first(sites.name)], :time))
    for s in sites.name
        DateTime.(getproperty(weather[s], :time)) == times ||
            throw(ArgumentError("weather for $s has different times from $(first(sites.name))"))
    end

    rows = _observed_periods(observed, times, sites.name)
    isempty(rows.periods) && throw(ArgumentError("the observed series and the weather have no " *
                                                 (rows.label === :time ? "hours" : "complete $(rows.label)s") *
                                                 " in common"))
    used = sort!(unique(reduce(vcat, rows.periods)))
    position = zeros(Int, length(times))
    position[used] = eachindex(used)
    cap = capacity === nothing ? [_online(s, times[used]) for s in eachrow(sites)] :
          _capacity_table(capacity, sites.name, times[used])
    subsets = IdDict()
    inputs = [prepare(s, get!(() -> _rows(weather[s.name], used), subsets, weather[s.name])) for s in eachrow(sites)]

    # leave out rows in which a site that the row covers and that is online has missing weather
    keep = [!any(cap[i][position[j]] > 0 && isnan(_cf(inputs[i], position[j], θ0)) for j in p, i in c)
            for (p, c) in zip(rows.periods, rows.cover)]
    any(keep) || throw(ArgumentError("every observed row has missing weather at a site online"))

    hour = [Int[] for _ in inputs]
    period = [Int[] for _ in inputs]
    capv = [Float64[] for _ in inputs]
    for (k, r) in enumerate(findall(keep)), i in rows.cover[r], j in rows.periods[r]
        u = position[j]
        c = cap[i][u]
        c > 0 || continue
        push!(hour[i], u)
        push!(period[i], k)
        push!(capv[i], c)
    end
    all(isempty, hour) && throw(ArgumentError("the fleet has no capacity online in the observed periods"))
    return _Fleet(inputs, hour, period, capv, rows.values[keep], rows.labels[keep], rows.label,
                  rows.site === nothing ? nothing : rows.site[keep])
end

# The rows of the observed series that the weather covers: for each, the hours of `times` in its period (one hour for
# an hourly series; every hour of a UTC month or year, which the weather must cover entirely, for a monthly or annual
# one), the indices of the sites it covers, its observed value, and its label.
function _observed_periods(observed, times::Vector{DateTime}, names)
    cols = Symbol.(propertynames(observed))
    :generation in cols || throw(ArgumentError("the observed series has no generation column"))
    label = :time in cols ? :time : :month in cols ? :month : :year in cols ? :year :
            throw(ArgumentError("the observed series needs a time column (hourly MW), a month column (monthly MWh) " *
                                "or a year column (annual MWh)"))
    period_of(t::DateTime) = label === :time ? t : label === :month ? Date(year(t), month(t)) : year(t)
    function key(x)
        label === :time && return DateTime(x)
        if label === :month
            x isa TimeType || throw(ArgumentError("month must be a Date or DateTime, not $(repr(x))"))
            return firstdayofmonth(Date(x))
        end
        x isa Integer || throw(ArgumentError("year must be an integer, not $(repr(x))"))
        return Int(x)
    end
    complete(k, h) = label === :time || length(h) == 24 * (label === :month ? daysinmonth(k) : daysinyear(k))

    index = Dict(n => i for (i, n) in enumerate(names))
    site_index(n) = get(index, n) do
        throw(ArgumentError("the observed series names site $n, which isn't in the fleet"))
    end
    all_sites = collect(eachindex(names))
    covers(x) = ismissing(x) ? all_sites : x isa AbstractString ? [site_index(x)] : sort!(unique(site_index.(x)))

    hours = Dict{typeof(period_of(DateTime(2000))), Vector{Int}}()
    for (i, t) in enumerate(times)
        push!(get!(hours, period_of(t), Int[]), i)
    end
    raw_site = :site in cols ? getproperty(observed, :site) : nothing
    periods, cover, values = Vector{Int}[], Vector{Int}[], Float64[]
    labels, site, seen = [], [], Set{Any}()
    partial = 0
    for (r, (x, g)) in enumerate(zip(getproperty(observed, label), getproperty(observed, :generation)))
        (ismissing(x) || ismissing(g) || isnan(g)) && continue
        k = key(x)
        c = covers(raw_site === nothing ? missing : raw_site[r])
        (k, c) in seen && throw(ArgumentError("the observed series repeats $label $k for the same sites"))
        push!(seen, (k, c))
        h = get(hours, k, nothing)
        h === nothing && continue
        if !complete(k, h)
            partial += 1
            continue
        end
        push!(periods, h)
        push!(cover, c)
        push!(values, g)
        push!(labels, k)
        raw_site === nothing || push!(site, raw_site[r])
    end
    partial > 0 && @warn "$partial observed $(label)s are left out: the weather covers only part of them"
    return (periods = periods, cover = cover, values = values, labels = identity.(labels), label = label,
            site = raw_site === nothing ? nothing : site)
end

function _capacity_table(capacity, names, times)
    row = Dict(t => i for (i, t) in enumerate(DateTime.(getproperty(capacity, :time))))
    idx = [get(row, t, 0) for t in times]
    gap = findfirst(==(0), idx)
    gap === nothing || throw(ArgumentError("capacity has no row for $(times[gap])"))
    cols = Symbol.(propertynames(capacity))
    return map(names) do n
        Symbol(n) in cols || throw(ArgumentError("capacity has no column $n"))
        c = getproperty(capacity, Symbol(n))[idx]
        all(x -> !ismissing(x) && x >= 0, c) || throw(ArgumentError("capacity of $n must be a number >= 0"))
        Float64.(c)
    end
end

# The rows `idx` of a weather table, as a named tuple of columns.
_rows(w, idx) = (; (c => getproperty(w, c)[idx] for c in Symbol.(propertynames(w)))...)

_cf(h::_WindHours, i::Integer, θ::NTuple{2, Float64}) = _wind_cf(h, i, θ[1], θ[2])
_cf(h::_PVHours, i::Integer, s::Float64) = _pv_cf(h, i, s)
_cf(h::_PVHours, i::Integer, d::_Derate) = _pv_cf(h, i, 1.0, 1 - d.keep)

_param(θ::AbstractVector, i) = θ[i]
_param(θ, i) = θ

# The fleet's simulated generation in each period, with calibration terms θ (one value for all sites, or one each).
function _series(f::_Fleet, θ)
    out = zeros(length(f.observed))
    for i in eachindex(f.inputs)
        h, θi = f.inputs[i], _param(θ, i)
        hours, periods, cap = f.hour[i], f.period[i], f.capacity[i]
        for j in eachindex(hours)
            out[periods[j]] += cap[j] * _cf(h, hours[j], θi)
        end
    end
    return out
end

function _bias(f::_Fleet, uncorrected)
    observed, simulated = sum(f.observed), sum(uncorrected)
    observed > 0 || throw(ArgumentError("the observed generation sums to $observed"))
    simulated > 0 || throw(ArgumentError("the uncorrected fleet generates nothing in the observed periods"))
    return observed / simulated
end

function _series_table(f::_Fleet, uncorrected, corrected)
    out = DataFrame(f.label => f.labels)
    f.site === nothing || (out.site = f.site)
    out.observed = f.observed
    out.uncorrected = uncorrected
    out.corrected = corrected
    return out
end

# Generation of one wind site over `hours`, each hour weighted by `weights`, with speed_scale a and speed_offset b.
function _energy(h::_WindHours, hours, weights, a, b)
    e = 0.0
    for j in eachindex(hours)
        e += weights[j] * _wind_cf(h, hours[j], a, b)
    end
    return e
end

# The speed_offset b for which a site's generation over `hours` with speed_scale a is ε times its uncorrected
# generation (Staffell and Pfenninger 2016, eq. 4). Generation rises with b until the speeds pass the peak of the power
# curve: b is bracketed by stepping up from the offset that brings every speed to 0, then found by bisection.
function _offset(h::_WindHours, hours, weights, a::Float64, ε::Float64)
    target = ε * _energy(h, hours, weights, 1.0, 0.0)
    lo = -a * maximum(h.speed[j] for j in hours)  # every corrected speed is 0
    e_lo = _energy(h, hours, weights, a, lo)
    e_lo >= target && return lo
    hi = 0.0
    while (e_hi = _energy(h, hours, weights, a, hi)) < target
        (e_hi < e_lo || hi >= OFFSET_MAX) &&
            throw(ArgumentError("no speed_offset gives $ε times the uncorrected generation with speed_scale $a"))
        lo, e_lo = hi, e_hi
        hi += OFFSET_STEP
    end
    return _bisect(b -> _energy(h, hours, weights, a, b), target, lo, hi; tol = 1e-6)
end

# x in [lo, hi] with f(x) = target, for a continuous f with f(lo) < target <= f(hi), to within tol.
function _bisect(f, target, lo, hi; tol)
    while hi - lo > tol
        mid = (lo + hi) / 2
        if f(mid) < target
            lo = mid
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# The minimum of f in [lo, hi] by golden-section search (Kiefer 1953), to within tol; f is assumed unimodal there.
function _golden(f, lo, hi; tol)
    r = (sqrt(5) - 1) / 2
    c, d = hi - r * (hi - lo), lo + r * (hi - lo)
    fc, fd = f(c), f(d)
    while hi - lo > tol
        if fc <= fd
            hi, d, fd = d, c, fc
            c = hi - r * (hi - lo)
            fc = f(c)
        else
            lo, c, fc = c, d, fd
            d = lo + r * (hi - lo)
            fd = f(d)
        end
    end
    return (lo + hi) / 2
end

# One speed_scale a and speed_offset b for the fleet that minimize the sum of squared hourly differences between the
# observed and simulated generation.
function _least_squares(f::_Fleet, scale_bounds::NTuple{2, Float64}, offset_bounds::NTuple{2, Float64})
    0 < scale_bounds[1] < scale_bounds[2] || throw(ArgumentError("scale_bounds must be increasing and positive"))
    offset_bounds[1] < offset_bounds[2] || throw(ArgumentError("offset_bounds must be increasing"))
    sse(a, b) = sum(abs2, f.observed .- _series(f, (a, b)))
    offset(a) = _golden(b -> sse(a, b), offset_bounds...; tol = 1e-5)
    a = _golden(a -> sse(a, offset(a)), scale_bounds...; tol = 1e-5)
    b = offset(a)
    for (name, x, (lo, hi)) in (("speed_scale", a, scale_bounds), ("speed_offset", b, offset_bounds))
        min(x - lo, hi - x) < 1e-3 && @warn "least-squares $name $x is at a bound of [$lo, $hi]"
    end
    return a, b
end
