# Grid cells nearest to each site, for gridded datasets on regular or curvilinear grids.

const EARTH_RADIUS_KM = 6371.0088  # mean Earth radius (IUGG)

"""
    haversine_km(lat1, lon1, lat2, lon2)

Great-circle distance in km between two points given in degrees.
"""
function haversine_km(lat1, lon1, lat2, lon2)
    a = sind((lat2 - lat1) / 2)^2 + cosd(lat1) * cosd(lat2) * sind((lon2 - lon1) / 2)^2
    return 2 * EARTH_RADIUS_KM * asin(sqrt(min(a, 1.0)))
end

"""
    nearest_cells(lat, lon, site_lat, site_lon; k = 1) -> (cells, distances)

The `k` grid cells nearest to each site, by great-circle distance. `lat` and `lon` are the cell centers: two matrices
of the same size (a curvilinear grid, such as WRF's `XLAT` and `XLONG`), or two vectors (a regular grid, whose cells
are all their pairs). Longitudes may be given in [-180, 180) or [0, 360).

Returns `cells`, a `length(site_lat)` × `k` matrix of `CartesianIndex{2}` into the grid (row = site, nearest first),
and `distances`, the matching distances in km.
"""
function nearest_cells(lat::AbstractMatrix, lon::AbstractMatrix, site_lat::AbstractVector, site_lon::AbstractVector;
                       k::Integer = 1)
    size(lat) == size(lon) || throw(DimensionMismatch("lat and lon must have the same size"))
    length(site_lat) == length(site_lon) || throw(DimensionMismatch("site_lat and site_lon must have the same length"))
    1 <= k <= length(lat) || throw(ArgumentError("k must be between 1 and the number of cells"))
    idx = CartesianIndices(lat)
    cells = Matrix{CartesianIndex{2}}(undef, length(site_lat), k)
    dist = Matrix{Float64}(undef, length(site_lat), k)
    d = Vector{Float64}(undef, length(lat))
    for s in eachindex(site_lat)
        for (i, c) in enumerate(idx)
            d[i] = haversine_km(site_lat[s], site_lon[s], lat[c], lon[c])
        end
        order = partialsortperm(d, 1:k)
        cells[s, :] .= idx[order]
        dist[s, :] .= d[order]
    end
    return cells, dist
end

function nearest_cells(lat::AbstractVector, lon::AbstractVector, site_lat::AbstractVector,
                       site_lon::AbstractVector; k::Integer = 1)
    return nearest_cells(repeat(lat, 1, length(lon)), repeat(permutedims(lon), length(lat), 1), site_lat, site_lon;
                         k = k)
end
