@testset "site table to sienna_ny series" begin
    sites = site_table(DataFrame(name = ["gen_1", "gen_2", "gen_3"],
                                 kind = ["onshore_wind", "utility_pv", "distributed_pv"],
                                 latitude = [42.5, 42.5, 40.8], longitude = [-76.0, -76.0, -73.9]))
    hours = standard_hours(1984)  # a leap year
    @test length(hours) == 8760
    @test !any(t -> month(t) == 2 && day(t) == 29, hours)
    @test first(hours) == DateTime(1984, 1, 1) && last(hours) == DateTime(1984, 12, 31, 23)

    # a year of synthetic weather, with 29 February, shared by the two sites in one cell
    t = collect(DateTime(1984, 1, 1):Hour(1):DateTime(1984, 12, 31, 23))
    n = length(t)
    cell = DataFrame(time = t, wind_speed = 6 .+ 3 .* sin.(2π .* (1:n) ./ 24), temperature = fill(283.0, n),
                     pressure = fill(100000.0, n), ghi = fill(400.0, n))
    weather = Dict("gen_1" => cell, "gen_2" => cell, "gen_3" => cell)
    cf = capacity_factors(sites, weather; profile = PowerLaw(), wind_height = 10)
    @test names(cf) == ["time", "gen_1", "gen_2", "gen_3"]
    @test nrow(cf) == n
    @test all(0 .<= Matrix(cf[:, 2:end]) .<= 1)
    @test cf.gen_2 ≈ solar_capacity_factor(sites[2, :], cell)

    path = joinpath(mktempdir(), "solar_1984.csv")
    write_sienna_series(path, cf, 1984; sites = ["gen_2", "gen_3"])
    back = CSV.read(path, DataFrame; types = Dict(:datetime => String))
    @test names(back) == ["datetime", "gen_2", "gen_3"]
    @test nrow(back) == 8760
    @test back.datetime[1] == "2019-01-01 00:00:00" && back.datetime[end] == "2019-12-31 23:00:00"
    # 1 March 1984 is relabelled 1 March 2019, after 29 February is dropped
    i = findfirst(==("2019-03-01 00:00:00"), back.datetime)
    @test back.gen_2[i] ≈ cf.gen_2[findfirst(==(DateTime(1984, 3, 1)), cf.time)]

    @test_throws ArgumentError capacity_factors(sites, Dict("gen_1" => cell); profile = PowerLaw(), wind_height = 10)
    @test_throws ArgumentError write_sienna_series(path, cf[1:100, :], 1984)
    @test_throws ArgumentError write_sienna_series(path, cf, 1984; sites = ["gen_9"])
end
