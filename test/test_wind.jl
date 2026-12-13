@testset "wind" begin
    @testset "power curves" begin
        @test length(turbine_names()) == 9
        c = turbine_curve("2020ATB_NREL_Reference_5.5MW_175")
        @test c.rated_kw == 5500 && c.hub_height == 120
        @test power_fraction(c, 2.0) == 0.0          # below cut-in
        @test power_fraction(c, 15.0) == 1.0          # rated
        @test power_fraction(c, 30.0) == 0.0          # above cut-out
        @test isnan(power_fraction(c, NaN))
        @test power_fraction(c, 3.125) ≈ (0 + 127 / 5500) / 2   # halfway between 3 and 3.25 m/s
        iec = turbine_curve("IEC_Class2_Normalized_Industry_Composite")
        @test isnan(iec.hub_height)
        @test maximum(iec.power) ≈ 1.0 atol = 0.01
        @test_throws ArgumentError turbine_curve("no_such_turbine")
        @test_throws ArgumentError PowerCurve("bad", [1.0, 1.0], [0.0, 1.0])
    end

    @testset "smoothing matches windpowerlib" begin
        # windpowerlib 0.2.2 smooth_power_curve, Staffell_Pfenninger, block_width 0.5, wind_speed_range 15
        ref = CSV.read(joinpath(REFERENCE, "wind_smoothing.csv"), DataFrame)
        c = turbine_curve("2020ATB_NREL_Reference_5.5MW_175")
        s = smooth(c; block_width = 0.5, wind_speed_range = 15.0, wind_speeds = ref.wind_speed)
        @test maximum(abs.(s.power .- ref.value)) < 1e-12
        # the default, finer sum is close to it
        f = fleet_curve(c.name)
        @test maximum(abs.(power_fraction.(Ref(f), ref.wind_speed) .- ref.value)) < 0.01
    end

    @testset "profiles match windpowerlib" begin
        # windpowerlib 0.2.2 hellman and logarithmic_profile
        ref = CSV.read(joinpath(REFERENCE, "wind_profiles.csv"), DataFrame)
        pl = [hub_speed(PowerLaw(r.alpha), r.u, r.z_ref, r.z_hub) for r in eachrow(ref)]
        ll = [hub_speed(LogLaw(), r.u, r.z_ref, r.z_hub; z0 = r.z0) for r in eachrow(ref)]
        @test maximum(abs.(pl .- ref.hellman)) < 1e-12
        @test maximum(abs.(ll .- ref.log)) < 1e-12
    end

    @testset "Monin-Obukhov" begin
        @test psi_m(0.0) == 0.0
        @test psi_m(-1e-12) ≈ 0.0 atol = 1e-10    # continuous at neutral
        @test psi_m(1e-12) ≈ 0.0 atol = 1e-10
        # Paulson at zeta = -1: x = 17^(1/4)
        x = 17^0.25
        @test psi_m(-1.0) ≈ 2log((1 + x) / 2) + log((1 + x^2) / 2) - 2atan(x) + π / 2
        # Beljaars and Holtslag at zeta = 1
        @test psi_m(1.0) ≈ -(1 + 0.667 * (1 - 5 / 0.35) * exp(-0.35) + 0.667 * 5 / 0.35)
        # neutral (L = Inf) is the log law; stable air has more shear, unstable less
        neutral = hub_speed(MoninObukhov(), 8.0, 10.0, 120.0; z0 = 0.1, L = Inf)
        @test neutral ≈ hub_speed(LogLaw(), 8.0, 10.0, 120.0; z0 = 0.1)
        @test hub_speed(MoninObukhov(), 8.0, 10.0, 120.0; z0 = 0.1, L = 200.0) > neutral
        @test hub_speed(MoninObukhov(), 8.0, 10.0, 120.0; z0 = 0.1, L = -200.0) < neutral
    end

    @testset "two-height power law" begin
        p = TwoHeightPowerLaw()
        # u doubles from 10 to 40 m: alpha = 0.5, so 160 m gives (160 / 10)^0.5 = 4 times u
        @test hub_speed(p, 2.0, 10.0, 160.0; u_upper = 4.0, z_upper = 40.0) ≈ 8.0
        # clamped, and 1/7 when the wind is too weak to fit
        @test hub_speed(p, 2.0, 10.0, 160.0; u_upper = 1.9, z_upper = 40.0) ≈ 2.0
        @test hub_speed(p, 0.2, 10.0, 160.0; u_upper = 3.0, z_upper = 40.0) ≈ 0.2 * 16^(1 / 7)
    end

    @testset "air density" begin
        # standard atmosphere: 1.225 kg/m^3 at sea level (288.15 K, 101325 Pa), about 1.2133 at 100 m
        T2 = 288.15 - 0.0065 * 2
        @test air_density(T2, 101325.0, 0.0) ≈ 1.225 atol = 1e-4
        @test air_density(T2, 101325.0, 100.0) ≈ 1.2133 atol = 1e-3
        @test air_density(T2, 101325.0, 0.0; specific_humidity = 0.01) < air_density(T2, 101325.0, 0.0)
        @test density_corrected_speed(10.0, 1.225) == 10.0
        @test density_corrected_speed(10.0, 1.225 / 8) ≈ 5.0
    end

    @testset "capacity factors" begin
        sites = site_table(DataFrame(name = ["w"], kind = ["onshore_wind"], latitude = [42.0], longitude = [-76.0],
                                     roughness_length = [0.1]))
        site = sites[1, :]
        n = 6
        w = DataFrame(wind_speed = [0.0, 3.0, 6.0, 9.0, 12.0, NaN], temperature = fill(288.15, n),
                      pressure = fill(101325.0, n), obukhov_length = fill(Inf, n))
        cf = wind_capacity_factor(site, w; profile = AtHubHeight(), wind_height = 120, density = false,
                                  smoothing = false)
        c = turbine_curve(site.turbine)
        @test cf[1:5] ≈ power_fraction.(Ref(c), w.wind_speed[1:5])
        @test isnan(cf[6])
        # density at 120 m is below standard, which lowers output below rated
        cfd = wind_capacity_factor(site, w; profile = AtHubHeight(), wind_height = 120, smoothing = false)
        @test all(cfd[2:4] .<= cf[2:4])
        # profiles: from 10 m the hub sees more wind
        cfp = wind_capacity_factor(site, w; profile = PowerLaw(), wind_height = 10, density = false,
                                   smoothing = false)
        @test cfp[4] ≈ power_fraction(c, 9.0 * 12^(1 / 7))
        cfm = wind_capacity_factor(site, w; profile = MoninObukhov(), wind_height = 10, density = false,
                                   smoothing = false)
        @test cfm[4] ≈ power_fraction(c, 9.0 * log(120 / 0.1) / log(10 / 0.1))
        # calibration and losses
        s2 = site_table(DataFrame(name = ["w"], kind = ["onshore_wind"], latitude = [42.0], longitude = [-76.0],
                                  speed_scale = [1.1], speed_offset = [-0.5], losses = [0.1]))[1, :]
        cfc = wind_capacity_factor(s2, w; profile = AtHubHeight(), wind_height = 120, density = false,
                                   smoothing = false)
        @test cfc[4] ≈ 0.9 * power_fraction(c, 1.1 * 9.0 - 0.5)
        @test cfc[1] == 0.0
        @test_throws ArgumentError wind_capacity_factor(s2, w; profile = LogLaw(), wind_height = 10)
        @test_throws ArgumentError wind_capacity_factor(s2, w; profile = TwoHeightPowerLaw(), wind_height = 10)
    end
end
