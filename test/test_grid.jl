@testset "grid cells" begin
    # one degree of latitude is about 111.2 km
    @test isapprox(haversine_km(40.0, -75.0, 41.0, -75.0), 111.19; atol = 0.01)
    @test haversine_km(40.0, -75.0, 40.0, -75.0) == 0.0

    lat = collect(40.0:0.5:43.0)
    lon = collect(-77.0:0.5:-73.0)
    cells, dist = nearest_cells(lat, lon, [41.1, 42.9], [-75.1, -73.2])
    @test cells[1, 1] == CartesianIndex(findfirst(==(41.0), lat), findfirst(==(-75.0), lon))
    @test cells[2, 1] == CartesianIndex(findfirst(==(43.0), lat), findfirst(==(-73.0), lon))
    @test dist[1, 1] ≈ haversine_km(41.1, -75.1, 41.0, -75.0)

    # a curvilinear grid gives the same answer as its regular equivalent; longitudes in [0, 360) work too
    LAT = repeat(lat, 1, length(lon))
    LON = repeat(permutedims(lon), length(lat), 1)
    c2, _ = nearest_cells(LAT, LON .+ 360, [41.1], [-75.1]; k = 4)
    @test c2[1, 1] == cells[1, 1]
    @test size(c2) == (1, 4)
    @test length(unique(c2)) == 4
end
