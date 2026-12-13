# Capacity factors in sienna_ny's series format.

"""
    standard_hours(year) -> Vector{DateTime}

The 8,760 UTC hours of `year` from 00:00 on 1 January, with 29 February removed in a leap year.
"""
function standard_hours(year::Integer)
    hours = collect(DateTime(year, 1, 1):Hour(1):DateTime(year, 12, 31, 23))
    return filter(t -> !(month(t) == 2 && day(t) == 29), hours)
end

"""
    write_sienna_series(path, cf, year; sites = nothing)

Write the capacity factors `cf` (from [`capacity_factors`](@ref)) for weather year `year` as a sienna_ny series file,
such as `time_series/<climate>/wind_<year>.csv` or `solar_<year>.csv`: a `datetime` column with the year's 8,760
standard hours ([`standard_hours`](@ref)) relabeled onto the 2019 calendar (`yyyy-mm-dd HH:MM:SS`), then one column
per plant. `sites` picks and orders the plant columns (all of them by default). `cf` must hold every standard hour of
`year`, and no missing values; other hours (29 February, other years) are dropped.
"""
function write_sienna_series(path::AbstractString, cf::AbstractDataFrame, year::Integer; sites = nothing)
    names_out = sites === nothing ? setdiff(names(cf), ["time"]) : String.(collect(sites))
    hours = standard_hours(year)
    rows = Dict(t => i for (i, t) in enumerate(cf.time))
    missing_hours = count(t -> !haskey(rows, t), hours)
    missing_hours == 0 || throw(ArgumentError("cf lacks $missing_hours of the standard hours of $year"))
    idx = [rows[t] for t in hours]
    out = DataFrame(datetime = Dates.format.(_relabel_2019.(hours), dateformat"yyyy-mm-dd HH:MM:SS"))
    for n in names_out
        n in names(cf) || throw(ArgumentError("cf has no column $n"))
        v = cf[idx, n]
        any(x -> ismissing(x) || isnan(x), v) && throw(ArgumentError("$n has missing values in $year"))
        out[!, n] = v
    end
    mkpath(dirname(abspath(path)))
    CSV.write(path, out)
    return path
end

_relabel_2019(t::DateTime) = DateTime(2019, month(t), day(t), hour(t))
