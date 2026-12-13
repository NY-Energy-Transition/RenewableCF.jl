@testset "site table" begin
    raw = DataFrame(name = ["w1", "w2", "pv1", "pv2"],
                    kind = ["onshore_wind", "offshore_wind", "utility_pv", "distributed_pv"],
                    latitude = [42.0, 40.5, 43.0, 41.0], longitude = [-76.0, -73.0, -75.0, -74.0])
    s = site_table(raw)
    @test s.turbine[1] == "2020ATB_NREL_Reference_5.5MW_175"
    @test s.hub_height[1] == 120.0
    @test s.hub_height[2] == 150.0
    @test ismissing(s.turbine[3]) && ismissing(s.dc_ac_ratio[1])
    @test s.tracking[3] == "single_axis" && s.tracking[4] == "fixed"
    @test s.tilt[4] == 20.0 && s.max_angle[3] == 45.0 && s.gcr[3] == 0.3
    @test s.losses[1] == 0.0
    @test isapprox(s.losses[3], 0.1408; atol = 1e-4)  # PVWatts' default total
    @test all(s.speed_scale .== 1) && all(s.speed_offset .== 0) && all(s.ghi_scale .== 1)

    # given values are kept; missing values take the default
    raw2 = copy(raw)
    raw2.hub_height = [100.0, missing, missing, missing]
    @test site_table(raw2).hub_height[1:2] == [100.0, 150.0]

    @test_throws ArgumentError site_table(DataFrame(name = ["a"], kind = ["hydro"], latitude = [40.0],
                                                    longitude = [-75.0]))
    @test_throws ArgumentError site_table(DataFrame(name = ["a", "a"], kind = ["utility_pv", "utility_pv"],
                                                    latitude = [40.0, 41.0], longitude = [-75.0, -75.0]))
    # a turbine with no hub height of its own needs one
    @test_throws ArgumentError site_table(DataFrame(name = ["a"], kind = ["onshore_wind"], latitude = [40.0],
                                                    longitude = [-75.0],
                                                    turbine = ["IEC_Class2_Normalized_Industry_Composite"]))
    @test_throws ArgumentError site_table(DataFrame(name = ["a"], kind = ["onshore_wind"], latitude = [40.0],
                                                    longitude = [-75.0], turbine = ["no_such_turbine"]))
end
