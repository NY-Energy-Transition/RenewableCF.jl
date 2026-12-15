# Bias correction of a weather product's irradiance by its clear-sky index kc: GHI over clear-sky GHI, mapped by
# quantile delta mapping onto the kc of ground measurements, month by month.

const KC_MIN_COS = 0.15                       # hours with a lower cos(zenith) at their middle have no kc
const KC_BAND = (0.15, 0.30)                  # the cos(zenith) band whose correction low-sun hours take
const KC_PROBS = collect(0.01:0.01:0.99)      # the quantiles of a mapping
const KC_MIN_HOURS = 200                      # fewer hours with a kc in a month's window: too few for quantiles

"""
    clearsky_haurwitz(cos_zenith) -> Float64

Clear-sky GHI (W/m^2) by Haurwitz's model, 1098 cos z exp(-0.057 / cos z) for the solar zenith angle z (Haurwitz 1945,
doi:10.1175/1520-0469(1945)002<0154:IIRTCA>2.0.CO;2, in the form of Reno, Hansen and Stein 2012, SAND2012-2389, eq.
18), and 0 with the sun at or below the horizon. It needs only the sun's position, so it can serve any product.
"""
# pvlib's clearsky.haurwitz has 0.059 in the exponent; at cos z = 0.15 its GHI is 1.3 % lower. A mapping fitted with
# either applies with the same one.
clearsky_haurwitz(cos_zenith::Real) = cos_zenith > 0 ? 1098 * cos_zenith * exp(-0.057 / cos_zenith) : 0.0

"""
    hour_means(values[, times]) -> Vector{Float64}

Means over hours of a series of instantaneous values at hourly time stamps: the value at each stamp becomes the mean
of the values at the two ends of the hour that ends there. Without `times`, the stamps are taken as consecutive hours.
With `times`, a value whose stamp is not one hour after the previous one (the first, or one after a gap such as a
dropped 29 February) keeps its own value, as does the first. With hour means, use the sun's position at the middle of
the hour (`sun_offset = Minute(-30)`).
"""
function hour_means(values::AbstractVector, times = nothing)
    times === nothing || length(times) == length(values) || throw(ArgumentError("values and times differ in length"))
    v = Float64.(values)
    follows(i) = i > 1 && (times === nothing || DateTime(times[i]) - DateTime(times[i - 1]) == Hour(1))
    return [follows(i) ? (v[i - 1] + v[i]) / 2 : v[i] for i in eachindex(v)]
end

"""
    kc_table(ghi, times, latitude, longitude; sun_offset = Minute(-30), min_cos = 0.15) -> DataFrame

The clear-sky index of a series of hourly GHI (W/m^2) at one place: a table with `time`, `month` (the UTC month of the
sun's position), `cos_zenith`, `clearsky` ([`clearsky_haurwitz`](@ref)), `ghi` and `kc` (GHI over clear-sky GHI, `NaN`
in hours whose `cos_zenith` is below `min_cos` or whose GHI is missing). The sun's position is taken at `times` plus
`sun_offset`: `Minute(-30)`, the default, for hour means stamped at the end of their hour.

The tables of several places and of ground stations can be stacked (`vcat`) into the samples that
[`fit_kc_mapping`](@ref) takes.
"""
function kc_table(ghi::AbstractVector, times::AbstractVector, latitude::Real, longitude::Real;
                  sun_offset::Period = Minute(-30), min_cos::Real = KC_MIN_COS)
    length(ghi) == length(times) || throw(ArgumentError("ghi and times differ in length"))
    t = DateTime.(times)
    cz = cosd.(sun_position(latitude, longitude, t; offset = sun_offset).zenith)
    cs = clearsky_haurwitz.(cz)
    g = [ismissing(x) ? NaN : Float64(x) for x in ghi]
    kc = [c >= min_cos && !isnan(x) ? x / s : NaN for (x, c, s) in zip(g, cz, cs)]
    return DataFrame(time = t, month = month.(t .+ sun_offset), cos_zenith = cz, clearsky = cs, ghi = g, kc = kc)
end

"""
    KcMapping

A month-by-month mapping of a product's clear-sky index onto observed ones, which [`fit_kc_mapping`](@ref) fits and
[`correct_ghi`](@ref) applies. Fields: `probs` (the quantile levels), `observed` and `reference` (12 × `length(probs)`:
each month's quantiles of the observed kc and of the product's kc over the fitted period), `kc_max` (each month's
largest observed kc, a cap on corrected values), `low_sun` (each month's factor for hours with the sun up but `cos z`
below `min_cos`), `min_cos`, `band` and `window` (the months on each side of a month that its quantiles pool).
[`kc_mapping_table`](@ref) writes one as a table and `KcMapping(table)` reads it back.
"""
struct KcMapping
    probs::Vector{Float64}
    observed::Matrix{Float64}
    reference::Matrix{Float64}
    kc_max::Vector{Float64}
    low_sun::Vector{Float64}
    min_cos::Float64
    band::Tuple{Float64, Float64}
    window::Int
end

_window(m, w) = Set(mod1.((m - w):(m + w), 12))

# piecewise-linear interpolation through knots (xk strictly increasing), constant beyond the end knots
function _interp(xk, yk, x)
    x <= xk[1] && return Float64(yk[1])
    x >= xk[end] && return Float64(yk[end])
    i = searchsortedlast(xk, x)
    return yk[i] + (yk[i + 1] - yk[i]) * (x - xk[i]) / (xk[i + 1] - xk[i])
end

# the quantile level of x in a series whose quantiles at `probs` are `q` (nondecreasing): linear between quantiles, the
# middle of the levels that a run of equal quantiles spans if x equals them, and the end levels beyond the ends
function _tau(q, probs, x)
    x < q[1] && return Float64(probs[1])
    x > q[end] && return Float64(probs[end])
    lo, hi = searchsortedfirst(q, x), searchsortedlast(q, x)
    lo <= hi && return (probs[lo] + probs[hi]) / 2
    return probs[hi] + (probs[lo] - probs[hi]) * (x - q[hi]) / (q[lo] - q[hi])
end

# quantiles at probs of the finite kc values in months `ms`, and their number
function _knots(kc, months, ms, probs)
    x = [k for (k, m) in zip(kc, months) if m in ms && isfinite(k)]
    isempty(x) && return nothing, 0
    return quantile(x, probs), length(x)
end

"""
    fit_kc_mapping(observed, reference; probs = 0.01:0.01:0.99, window = 1, min_cos = 0.15, band = (0.15, 0.30))
        -> KcMapping

Fit a mapping of a product's clear-sky index kc onto observed kc, for each calendar month: the quantiles at `probs` of
the observed kc and of the product's kc in the hours of that month and of `window` months on each side (with the
default, a three-month window centered on the month), pooled over every place in each sample. `observed` and
`reference` are tables like [`kc_table`](@ref)'s (columns `month`, `kc` and `cos_zenith`), stacked over the ground
stations and over the product's cells; they need not cover the same hours or places. Hours whose `cos_zenith` is
below `min_cos` are left out.

[`correct_ghi`](@ref) applies the mapping by quantile delta mapping (Cannon, Sobie and Murdock 2015,
doi:10.1175/JCLI-D-14-00754.1) in its ratio form. Each month also gets `kc_max`, its window's largest observed kc, and
`low_sun`, the ratio of corrected to uncorrected GHI over the reference's hours of the month with `cos_zenith` in
`band`, each corrected with its quantile level in the pooled reference: the factor that hours with the sun up but below
`min_cos`, which have no kc, take. The reference's lowest quantile must be above 0, since the correction divides by
the reference's quantiles: mark hours with the sun up and no GHI as missing rather than 0.
"""
function fit_kc_mapping(observed, reference; probs = KC_PROBS, window::Integer = 1, min_cos::Real = KC_MIN_COS,
                        band = KC_BAND)
    p = collect(Float64, probs)
    issorted(p) && all(0 .< p .< 1) || throw(ArgumentError("probs must increase within (0, 1)"))
    0 <= window <= 5 || throw(ArgumentError("window must be 0 to 5 months"))
    obs, ref = Matrix{Float64}(undef, 12, length(p)), Matrix{Float64}(undef, 12, length(p))
    kc_max = zeros(12)
    okc = [c >= min_cos ? k : NaN for (k, c) in zip(observed.kc, observed.cos_zenith)]
    rkc = [c >= min_cos ? k : NaN for (k, c) in zip(reference.kc, reference.cos_zenith)]
    for m in 1:12
        ms = _window(m, window)
        qo, no = _knots(okc, observed.month, ms, p)
        qr, nr = _knots(rkc, reference.month, ms, p)
        (qo === nothing || qr === nothing) &&
            throw(ArgumentError("month $m: no observed or no reference hours with cos(zenith) >= $min_cos"))
        qr[1] > 0 || throw(ArgumentError("month $m: the reference's kc at level $(p[1]) is $(qr[1]); mark hours with " *
                                         "the sun up and no GHI as missing"))
        obs[m, :], ref[m, :] = qo, qr
        kc_max[m] = maximum(k for (k, mo) in zip(okc, observed.month) if mo in ms && isfinite(k))
    end
    mapping = KcMapping(p, obs, ref, kc_max, ones(12), Float64(min_cos), (Float64(band[1]), Float64(band[2])),
                        Int(window))
    # low-sun factors: the reference's own hours in the band, mapped against the reference's quantiles
    for m in 1:12
        k = [i for i in eachindex(reference.kc)
             if reference.month[i] == m && band[1] <= reference.cos_zenith[i] < band[2] && isfinite(reference.kc[i])]
        isempty(k) && continue
        cs = clearsky_haurwitz.(reference.cos_zenith[k])
        raw = sum(reference.kc[k] .* cs)
        mapped = sum(_map_kc(mapping, m, x, view(ref, m, :)) * c for (x, c) in zip(reference.kc[k], cs))
        raw > 0 && (mapping.low_sun[m] = mapped / raw)
    end
    return mapping
end

# quantile delta mapping of one kc value x in month m, given the quantiles `target` of x's own series in m's window
function _map_kc(mp::KcMapping, m::Integer, x::Real, target)
    τ = _tau(target, mp.probs, x)
    qo = _interp(mp.probs, view(mp.observed, m, :), τ)
    qr = _interp(mp.probs, view(mp.reference, m, :), τ)
    return clamp(qo * x / qr, 0.0, mp.kc_max[m])
end

"""
    apply_kc_mapping(mapping, kc, months) -> Vector{Float64}

Corrected clear-sky indices: each finite value x of `kc` (with its calendar month in `months`) becomes
Q_obs(τ) x / Q_ref(τ), quantile delta mapping in its ratio form (Cannon et al. 2015), where τ is x's quantile level
within the series `kc` itself (the hours of its month's window) and Q_obs and Q_ref are the mapping's quantile
functions for that month, interpolated linearly between the levels and held at the end levels beyond them. The result
is bounded below by 0 and above by the month's `kc_max`. On the pooled reference sample of the fit, this is plain
quantile mapping; on another series (one place of the sample, another period or another climate), it keeps that
series' departure from the pooled reference at each quantile. Each month's window must hold at least 200 finite values
of `kc`, or the series' own quantiles can't be estimated: correct at least a year at a time. `NaN` stays `NaN`.
"""
function apply_kc_mapping(mp::KcMapping, kc::AbstractVector, months::AbstractVector)
    length(kc) == length(months) || throw(ArgumentError("kc and months differ in length"))
    out = fill(NaN, length(kc))
    for m in 1:12
        idx = [i for i in eachindex(kc) if months[i] == m && isfinite(kc[i])]
        isempty(idx) && continue
        target, n = _knots(kc, months, _window(m, mp.window), mp.probs)
        n < KC_MIN_HOURS && throw(ArgumentError("month $m: $n hours with a kc in its window, fewer than " *
                                                "$KC_MIN_HOURS; correct a longer series"))
        for i in idx
            out[i] = _map_kc(mp, m, kc[i], target)
        end
    end
    return out
end

"""
    correct_ghi(mapping, ghi, times, latitude, longitude; sun_offset = Minute(-30)) -> Vector{Float64}

GHI (W/m^2) of one place corrected by a [`KcMapping`](@ref): hours with `cos z` at least the mapping's `min_cos` get
the clear-sky GHI times their corrected kc ([`apply_kc_mapping`](@ref), with τ from this series), hours with the sun
up but lower get their GHI times the month's `low_sun` factor, and other hours keep their GHI. `ghi` is a series of
hour means stamped at the end of their hour (see [`hour_means`](@ref) for a product with instantaneous values), and
`sun_offset` is as in [`kc_table`](@ref). The series should span a year or more, so that each month's window holds
enough hours for its own quantiles.
"""
function correct_ghi(mp::KcMapping, ghi::AbstractVector, times::AbstractVector, latitude::Real, longitude::Real;
                     sun_offset::Period = Minute(-30))
    t = kc_table(ghi, times, latitude, longitude; sun_offset = sun_offset, min_cos = mp.min_cos)
    kc = apply_kc_mapping(mp, t.kc, t.month)
    out = copy(t.ghi)
    for i in eachindex(out)
        if isfinite(kc[i])
            out[i] = kc[i] * t.clearsky[i]
        elseif t.cos_zenith[i] > 0 && !isnan(out[i])
            out[i] *= mp.low_sun[t.month[i]]
        end
    end
    return out
end

"""
    kc_mapping_table(mapping) -> DataFrame

A [`KcMapping`](@ref) as a table, one row per month and quantile level: `month`, `prob`, `observed` and `reference`
(the quantiles), and the month's `kc_max` and `low_sun`, with `min_cos`, `band_low`, `band_high` and `window` repeated
on every row. `KcMapping(table)` reads it back.
"""
function kc_mapping_table(mp::KcMapping)
    n = length(mp.probs)
    return DataFrame(month = repeat(1:12; inner = n), prob = repeat(mp.probs, 12),
                     observed = vec(permutedims(mp.observed)), reference = vec(permutedims(mp.reference)),
                     kc_max = repeat(mp.kc_max; inner = n), low_sun = repeat(mp.low_sun; inner = n),
                     min_cos = mp.min_cos, band_low = mp.band[1], band_high = mp.band[2], window = mp.window)
end

function KcMapping(t)
    months = Int.(t.month)
    sort(unique(months)) == 1:12 || throw(ArgumentError("a mapping table needs months 1 to 12"))
    p = sort(Float64.(t.prob[months .== 1]))
    n = length(p)
    obs, ref = Matrix{Float64}(undef, 12, n), Matrix{Float64}(undef, 12, n)
    kc_max, low_sun = zeros(12), zeros(12)
    for m in 1:12
        r = findall(==(m), months)
        r = r[sortperm(t.prob[r])]
        length(r) == n && Float64.(t.prob[r]) == p ||
            throw(ArgumentError("month $m has other quantile levels than month 1"))
        obs[m, :], ref[m, :] = t.observed[r], t.reference[r]
        kc_max[m], low_sun[m] = t.kc_max[r[1]], t.low_sun[r[1]]
    end
    return KcMapping(p, obs, ref, kc_max, low_sun, Float64(t.min_cos[1]), (Float64(t.band_low[1]),
                     Float64(t.band_high[1])), Int(t.window[1]))
end
