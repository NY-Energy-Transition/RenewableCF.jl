@testset "solar" begin
    @testset "irradiance pieces" begin
        # the Earth is nearest the sun in early January
        @test extra_radiation(3) > extra_radiation(185)
        @test 1310 < extra_radiation(185) < extra_radiation(3) < 1420
        # Erbs: all diffuse below the horizon cut-off; closure ghi = dhi + dni cos(z)
        e = erbs(300.0, 88.0, 1367.0)
        @test e.dni == 0.0 && e.dhi == 300.0
        e = erbs(600.0, 40.0, 1367.0)
        @test e.dhi + e.dni * cosd(40.0) ≈ 600.0
        # an isotropic sky on a horizontal surface is the DHI; Hay-Davies and Perez reduce to it there too
        @test isotropic(0.0, 100.0) == 100.0
        @test haydavies(0.0, 180.0, 100.0, 0.0, 1367.0, 30.0, 180.0) ≈ 100.0
        @test ground_diffuse(0.0, 500.0, 0.25) == 0.0
        @test ground_diffuse(90.0, 500.0, 0.2) ≈ 50.0
        @test isnan(relative_airmass(91.0))
        @test relative_airmass(0.0) ≈ 1.0 atol = 1e-3
        @test iam_physical(0.0) ≈ 1.0
        @test 0 < iam_physical(80.0) < iam_physical(60.0) < 1
        # inverter: clips at the AC rating, never negative
        @test pvwatts_inverter(2.0, 1 / 0.96) == 1.0
        @test pvwatts_inverter(0.0, 1 / 0.96) == 0.0
        @test pvwatts_inverter(1e-5, 1 / 0.96) == 0.0
        # tracker: horizontal at solar noon on the equinox, flat (NaN) at night
        t = singleaxis(30.0, 180.0; backtrack = false)
        @test t.theta ≈ 0.0 atol = 1e-12
        @test isnan(singleaxis(95.0, 180.0).theta)
        @test singleaxis(80.0, 90.0; backtrack = false, max_angle = 45.0).theta ≈ -45.0
    end

    ref = CSV.read(joinpath(REFERENCE, "solar_chain.csv"), DataFrame)
    ref.time = DateTime.(ref.time)
    systems = Dict(
        "tracker_perez" => (tracking = "single_axis", tilt = 0.0, azimuth = 180.0, max_angle = 45.0, gcr = 0.3,
                            backtrack = true, transposition = "perez"),
        "tracker_nobacktrack_haydavies" => (tracking = "single_axis", tilt = 0.0, azimuth = 180.0, max_angle = 60.0,
                                            gcr = 0.4, backtrack = false, transposition = "haydavies"),
        "fixed_perez" => (tracking = "fixed", tilt = 20.0, azimuth = 180.0, max_angle = 45.0, gcr = 0.3,
                          backtrack = true, transposition = "perez"),
        "fixed_isotropic" => (tracking = "fixed", tilt = 35.0, azimuth = 200.0, max_angle = 45.0, gcr = 0.3,
                              backtrack = true, transposition = "isotropic"),
    )
    site_for(name, lat, lon) = site_table(DataFrame(; name = [name], kind = ["utility_pv"], latitude = [lat],
                                                    longitude = [lon], dc_ac_ratio = [1.3], gamma_pdc = [-0.0037],
                                                    losses = [0.14], inverter_efficiency = [0.96],
                                                    albedo = [0.25],
                                                    (k => [v] for (k, v) in pairs(systems[name]))...))[1, :]

    @testset "solar position matches pvlib" begin
        # pvlib 0.16.1 spa_python (numpy) with delta_t = 67 s. SolarPosition.jl's port of SPA differs from it by up
        # to about 4e-8 degrees in zenith and 2e-7 degrees in azimuth (2026-12-12).
        for g in groupby(ref, :system)
            sun = sun_position(g.latitude[1], g.longitude[1], g.time)
            @test maximum(abs.(sun.zenith .- g.zenith)) < 1e-6
            @test maximum(abs.(sun.apparent_zenith .- g.apparent_zenith)) < 1e-6
            @test maximum(abs.(sun.azimuth .- g.azimuth)) < 1e-6
        end
    end

    @testset "Erbs matches pvlib" begin
        e = erbs.(ref.ghi, ref.zenith, extra_radiation.(dayofyear.(ref.time)))
        @test maximum(abs.(getfield.(e, :dni) .- ref.dni_erbs)) < 1e-9
        @test maximum(abs.(getfield.(e, :dhi) .- ref.dhi_erbs)) < 1e-9
    end

    @testset "PV chain matches pvlib" begin
        # with pvlib's solar positions, the whole chain from GHI to AC output
        for g in groupby(ref, :system)
            site = site_for(g.system[1], g.latitude[1], g.longitude[1])
            pac = pv_output(site, g.ghi, g.temp_air, g.wind_speed, dayofyear.(g.time), g.zenith, g.apparent_zenith,
                            g.azimuth)
            @test maximum(abs.(pac .- g.pac)) < 1e-10
        end
    end

    @testset "capacity factors" begin
        # the whole chain with SolarPosition.jl's positions, on all four systems
        for g in groupby(ref, :system)
            s = site_for(g.system[1], g.latitude[1], g.longitude[1])
            w = DataFrame(time = g.time, ghi = g.ghi, temperature = g.temp_air .+ 273.15, wind_speed = g.wind_speed)
            @test maximum(abs.(solar_capacity_factor(s, w) .- g.pac)) < 1e-6
        end
        g = ref[ref.system .== "tracker_perez", :]
        site = site_for("tracker_perez", g.latitude[1], g.longitude[1])
        w = DataFrame(time = g.time, ghi = g.ghi, temperature = g.temp_air .+ 273.15, wind_speed = g.wind_speed)
        cf = solar_capacity_factor(site, w)
        @test all(0 .<= cf .<= 1)
        @test all(cf[g.apparent_zenith .> 90] .== 0)
        # calibration scales GHI; a missing GHI gives NaN
        s2 = merge(copy(site), (ghi_scale = 0.5,))
        w_half = copy(w)
        w_half.ghi .*= 0.5
        @test solar_capacity_factor(s2, w) ≈ solar_capacity_factor(site, w_half)
        w2 = copy(w)
        w2.ghi[1] = NaN
        @test isnan(solar_capacity_factor(site, w2)[1])
        # given DNI and DHI are used in place of Erbs
        e = erbs.(g.ghi, g.zenith, extra_radiation.(dayofyear.(g.time)))
        w3 = copy(w)
        w3.dni = getfield.(e, :dni)
        w3.dhi = getfield.(e, :dhi)
        @test solar_capacity_factor(site, w3) ≈ cf
        @test_throws ArgumentError solar_capacity_factor(site_table(DataFrame(name = ["w"], kind = ["onshore_wind"],
                                                                              latitude = [42.0],
                                                                              longitude = [-76.0]))[1, :], w)
    end
end
