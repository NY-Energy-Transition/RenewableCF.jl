@testset "calibration" begin
    # two years of synthetic hourly weather: three wind cells and one PV cell
    t = collect(DateTime(2018, 1, 1):Hour(1):DateTime(2019, 12, 31, 23))
    n = length(t)
    x = 1:n
    speed(ph) = max.(0, 7 .+ 3 .* sin.(2π .* (x .+ ph) ./ 24) .+ 4 .* sin.(2π .* (x .+ 3ph) ./ (24 * 4.7)) .+
                        2.5 .* sin.(2π .* x ./ (24 * 11.3) .+ ph) .+ 2 .* sin.(2π .* x ./ 8766))
    wind_cell(ph) = DataFrame(time = t, wind_speed = speed(ph), temperature = 278 .+ 12 .* sin.(2π .* x ./ 8766),
                              pressure = fill(99000.0, n))
    cells = Dict("w1" => wind_cell(0), "w2" => wind_cell(5), "w3" => wind_cell(11))
    kw = (profile = AtHubHeight(), wind_height = 100)
    # two composite curves and a reference turbine; w2 comes online partway through, w3 retires partway through
    winds = site_table(DataFrame(name = ["w1", "w2", "w3"], kind = "onshore_wind", latitude = 42.0,
                                 longitude = -76.0,
                                 turbine = ["IEC_Class2_Normalized_Industry_Composite",
                                            "IEC_Class3_Normalized_Industry_Composite",
                                            "2020ATB_NREL_Reference_5.5MW_175"],
                                 hub_height = [80.0, 90.0, missing], capacity = [100.0, 50.0, 200.0],
                                 online_date = [missing, Date(2018, 7, 1), missing],
                                 retirement_date = [missing, missing, DateTime(2019, 3, 15, 12)]))

    # the fleet's hourly generation (MW) from the public functions, with the site table's calibration terms
    function fleet_mw(sites, weather)
        cap = online_capacity(sites, t)
        cf = capacity_factors(sites, weather; kw...)
        return vec(sum(Matrix(cap[:, sites.name]) .* Matrix(cf[:, sites.name]); dims = 2))
    end
    monthly(obs) = combine(groupby(transform(obs, :time => ByRow(firstdayofmonth ∘ Date) => :month), :month),
                           :generation => sum => :generation)
    annual(obs) = combine(groupby(transform(obs, :time => ByRow(year) => :year), :year),
                          :generation => sum => :generation)
    with_terms(sites; kw...) = (s = copy(sites); for (k, v) in kw; s[!, k] .= v; end; s)
    # each site's annual generation (MWh), one row per site and year
    function site_years(sites, weather)
        cap = online_capacity(sites, t)
        cf = capacity_factors(sites, weather; kw...)
        return DataFrame([(site = s, year = y, generation = sum(cap[!, s][year.(t) .== y] .* cf[!, s][year.(t) .== y]))
                          for s in sites.name for y in (2018, 2019)])
    end
    # hours missing from an hourly series: a gap of ten weeks and every seventh hour
    present = .!((DateTime(2018, 7, 10) .<= t .< DateTime(2018, 9, 18)) .| (x .% 7 .== 0))

    @testset "capacity online" begin
        cap = online_capacity(winds, t)
        @test names(cap) == ["time", "w1", "w2", "w3"]
        @test all(cap.w1 .== 100)
        @test all(cap.w2[t .< DateTime(2018, 7, 1)] .== 0) && all(cap.w2[t .>= DateTime(2018, 7, 1)] .== 50)
        @test cap.w3[findfirst(==(DateTime(2019, 3, 15, 11)), t)] == 200
        @test all(cap.w3[t .>= DateTime(2019, 3, 15, 12)] .== 0)
        @test_throws ArgumentError online_capacity(select(winds, Not(:capacity)), t)
    end

    @testset "wind: Staffell and Pfenninger's correction" begin
        # "observed" generation with bias epsilon = 0.7: speed_scale 0.6 * 0.7 + 0.2 and, for each site, the offset
        # for which its generation, each hour weighted by its capacity online, is 0.7 times its uncorrected
        # generation (found here by bisection on wind_capacity_factor)
        ε, a = 0.7, 0.62
        cap = online_capacity(winds, t)
        offsets = map(eachrow(winds)) do s
            gen(a, b) = sum(cap[!, s.name] .* wind_capacity_factor(merge(copy(s), (speed_scale = a, speed_offset = b)),
                                                                   cells[s.name]; kw...))
            target = ε * gen(1.0, 0.0)
            lo, hi = -5.0, 5.0
            @assert gen(a, lo) < target < gen(a, hi)
            for _ in 1:60
                mid = (lo + hi) / 2
                gen(a, mid) < target ? (lo = mid) : (hi = mid)
            end
            (lo + hi) / 2
        end
        truth = with_terms(winds; speed_scale = a)
        truth.speed_offset .= offsets
        obs = DataFrame(time = t, generation = fleet_mw(truth, cells))

        for target in (obs, monthly(obs), annual(obs), site_years(truth, cells))
            r = fit_wind(winds, cells, target; kw...)
            @test r.method == :energy
            @test r.epsilon ≈ ε rtol = 1e-10
            @test r.speed_scale ≈ a rtol = 1e-10
            @test r.speed_offset ≈ offsets atol = 1e-5
            @test nrow(r.series) == nrow(target)
            @test sum(r.series.corrected) ≈ sum(target.generation) rtol = 1e-6
            @test sum(r.series.uncorrected) ≈ sum(target.generation) / ε rtol = 1e-10
        end
        # rows that cover two of the three sites: w3 gets no offset
        w12 = filter(:site => !=("w3"), site_years(truth, cells))
        two = DataFrame(site = [["w1", "w2"], ["w1", "w2"]], year = [2018, 2019],
                        generation = [sum(g.generation) for g in groupby(w12, :year)])
        r = fit_wind(winds, cells, two; kw...)
        @test r.epsilon ≈ ε rtol = 1e-10
        @test r.speed_offset[1:2] ≈ offsets[1:2] atol = 1e-5
        @test isnan(r.speed_offset[3])
        @test r.series.site == two.site
        # an hourly series with gaps: epsilon is the ratio over the hours present
        r = fit_wind(winds, cells, obs[present, :]; kw...)
        @test r.epsilon ≈ sum(obs.generation[present]) / sum(fleet_mw(winds, cells)[present]) rtol = 1e-10
        @test sum(r.series.corrected) ≈ sum(obs.generation[present]) rtol = 1e-6
        # the capacity table gives the same fit as the site table's dates; ignoring the dates gives another
        @test fit_wind(winds, cells, obs; capacity = online_capacity(winds, t), kw...).epsilon ≈ ε rtol = 1e-10
        always = online_capacity(select(winds, Not([:online_date, :retirement_date])), t)
        @test !isapprox(fit_wind(winds, cells, obs; capacity = always, kw...).epsilon, ε; rtol = 0.01)
        # the site table's own calibration terms don't change the fit
        @test fit_wind(truth, cells, obs; kw...).epsilon ≈ ε rtol = 1e-10
    end

    @testset "wind: least squares" begin
        truth = with_terms(winds; speed_scale = 0.8, speed_offset = 1.2)
        obs = DataFrame(time = t, generation = fleet_mw(truth, cells))
        r = fit_wind(winds, cells, obs; method = :least_squares, kw...)
        @test r.speed_scale ≈ 0.8 atol = 1e-4
        @test all(r.speed_offset .≈ r.speed_offset[1])
        @test r.speed_offset[1] ≈ 1.2 atol = 1e-3
        @test r.series.corrected ≈ obs.generation rtol = 1e-4
        r = fit_wind(winds, cells, obs[present, :]; method = :least_squares, kw...)
        @test r.speed_scale ≈ 0.8 atol = 1e-4
        @test r.speed_offset[1] ≈ 1.2 atol = 1e-3
        @test r.series.time == t[present]
        @test_throws ArgumentError fit_wind(winds, cells, monthly(obs); method = :least_squares, kw...)
        @test_throws ArgumentError fit_wind(winds, cells, obs; method = :quantiles, kw...)
    end

    @testset "wind: correcting other sites" begin
        # new sites with other turbines and a PV row; each wind site's mean capacity factor becomes 0.7 times its own
        new = site_table(DataFrame(name = ["n1", "n2", "p"], kind = ["onshore_wind", "onshore_wind", "utility_pv"],
                                   latitude = 42.0, longitude = -76.0,
                                   turbine = ["2020ATB_NREL_Reference_7MW_200", "2020ATB_NREL_Reference_4MW_150",
                                              missing]))
        weather = Dict("n1" => cells["w1"], "n2" => cells["w2"])
        c = calibrate_wind(new, weather, 0.7; kw...)
        @test c.speed_scale[1:2] ≈ [0.62, 0.62]
        @test c.speed_scale[3] == 1 && c.speed_offset[3] == 0
        for s in ("n1", "n2")
            row = new[new.name .== s, :][1, :]
            uncorrected = sum(wind_capacity_factor(row, weather[s]; kw...))
            corrected = sum(wind_capacity_factor(c[c.name .== s, :][1, :], weather[s]; kw...))
            @test corrected ≈ 0.7 * uncorrected rtol = 1e-6
        end
        @test new.speed_scale == [1, 1, 1]  # the input is not changed
        @test_throws ArgumentError calibrate_wind(new, weather, 0.0; kw...)
    end

    sun = sun_position(42.0, -76.0, t)
    cloud = 0.55 .+ 0.4 .* sin.(2π .* x ./ (24 * 3.3)) .* sin.(2π .* x ./ (24 * 7.9))
    pv_cell = DataFrame(time = t, ghi = max.(0, 1000 .* cosd.(sun.zenith)) .* cloud,
                        temperature = 283 .+ 10 .* sin.(2π .* x ./ 8766), wind_speed = fill(3.0, n))
    pvs = site_table(DataFrame(name = ["p1", "p2"], kind = "utility_pv", latitude = [42.0, 42.1],
                               longitude = [-76.0, -76.1], capacity = [20.0, 80.0],
                               online_date = [missing, Date(2019, 2, 1)]))
    pv_cells = Dict("p1" => pv_cell, "p2" => pv_cell)

    @testset "PV" begin
        obs = DataFrame(time = t, generation = fleet_mw(with_terms(pvs; ghi_scale = 0.85), pv_cells))
        truth = with_terms(pvs; ghi_scale = 0.85)
        # the fleet's hourly series with gaps, monthly and annual series, each plant's annual generation, and the
        # monthly generation of p1 alone
        p1 = monthly(DataFrame(time = t, generation = fleet_mw(truth[1:1, :], pv_cells)))
        p1.site .= "p1"
        for target in (obs[present, :], monthly(obs), annual(obs), site_years(truth, pv_cells), p1)
            r = fit_pv(pvs, pv_cells, target)
            @test r.ghi_scale ≈ 0.85 atol = 1e-7
            @test sum(r.series.corrected) ≈ sum(target.generation) rtol = 1e-8
        end
        @test fit_pv(pvs, pv_cells, obs).epsilon ≈ sum(obs.generation) / sum(fleet_mw(pvs, pv_cells)) rtol = 1e-10
        # more than the fleet can produce at any scale
        @test_throws ArgumentError fit_pv(pvs, pv_cells, transform(obs, :generation => (g -> 10 .* g) => :generation))
    end

    @testset "PV DC losses" begin
        truth = with_terms(pvs; losses = 0.22)
        obs = DataFrame(time = t, generation = fleet_mw(truth, pv_cells))
        for target in (obs[present, :], monthly(obs), annual(obs), site_years(truth, pv_cells))
            r = fit_pv_losses(pvs, pv_cells, target)
            @test r.losses ≈ 0.22 atol = 1e-7
            @test sum(r.series.corrected) ≈ sum(target.generation) rtol = 1e-8
        end
        ε = sum(obs.generation) / sum(fleet_mw(pvs, pv_cells))
        @test fit_pv_losses(pvs, pv_cells, obs).epsilon ≈ ε rtol = 1e-10
        # the site table's ghi_scale is not applied
        @test fit_pv_losses(with_terms(pvs; ghi_scale = 0.5), pv_cells, obs).losses ≈ 0.22 atol = 1e-7
        # more than the fleet produces with no losses
        @test_throws ArgumentError fit_pv_losses(pvs, pv_cells,
                                                 transform(obs, :generation => (g -> 2 .* g) => :generation))
    end

    @testset "edge cases" begin
        obs = DataFrame(time = t, generation = fleet_mw(winds, cells))
        # no overlap between the weather and the observations
        later = DataFrame(time = t .+ Year(10), generation = obs.generation)
        @test_throws ArgumentError fit_wind(winds, cells, later; kw...)
        @test_throws ArgumentError fit_wind(winds, cells, monthly(later); kw...)
        # a month that the weather covers only in part is not used
        half = Dict(k => v[1:(24 * 15), :] for (k, v) in cells)
        @test_throws ArgumentError fit_wind(winds, half, monthly(obs); kw...)
        # weather without 29 February: the leap year 2020 is left out of an annual fit, with a warning
        t3 = collect(DateTime(2020, 1, 1):Hour(1):DateTime(2021, 12, 31, 23))
        noleap = filter(h -> !(month(h) == 2 && day(h) == 29), t3)
        w3 = Dict(k => DataFrame(time = noleap, wind_speed = fill(8.0, length(noleap)),
                                 temperature = fill(283.0, length(noleap)), pressure = fill(99000.0, length(noleap)))
                  for k in winds.name)
        years = DataFrame(year = [2020, 2021], generation = 1e5)
        r = @test_logs (:warn, r"1 observed years are left out") fit_wind(winds[1:1, :], w3, years; kw...)
        @test r.series.year == [2021]
        part = Dict(k => v[(24 * 15 + 1):end, :] for (k, v) in cells)
        r = @test_logs (:warn, r"1 observed months are left out") fit_wind(winds, part, monthly(obs); kw...)
        @test nrow(r.series) == 23

        # a fleet with no capacity online, observations that sum to 0, no time column, and two kinds of plant
        @test_throws ArgumentError fit_wind(with_terms(winds; capacity = 0.0), cells, obs; kw...)
        @test_throws ArgumentError fit_wind(with_terms(winds; online_date = Date(2030, 1, 1)), cells, obs; kw...)
        @test_throws ArgumentError fit_wind(winds, cells, with_terms(obs; generation = 0.0); kw...)
        @test_throws ArgumentError fit_wind(winds, cells, rename(obs, :time => :hour); kw...)
        @test_throws ArgumentError fit_wind(vcat(winds, pvs; cols = :union), merge(cells, pv_cells), obs; kw...)
        # a site that isn't in the fleet, a month or year of the wrong type, and a repeated row
        @test_throws ArgumentError fit_wind(winds, cells, DataFrame(site = "w9", year = 2018, generation = 1.0); kw...)
        @test_throws ArgumentError fit_wind(winds, cells, DataFrame(month = [1, 2], generation = [1.0, 2.0]); kw...)
        @test_throws ArgumentError fit_wind(winds, cells, DataFrame(year = [2018.5], generation = [1.0]); kw...)
        @test_throws ArgumentError fit_wind(winds, cells, vcat(annual(obs), annual(obs)); kw...)

        # missing values: an observed hour, and an hour of weather at a site online, are left out; missing weather at
        # a site not yet online is not
        obs2 = allowmissing(copy(obs))
        obs2.generation[1] = missing
        obs2.generation[2] = NaN
        gaps = Dict(k => copy(v) for (k, v) in cells)
        gaps["w1"].wind_speed[100] = NaN
        gaps["w2"].wind_speed[200] = NaN  # w2 comes online in July 2018
        @test nrow(fit_wind(winds, gaps, obs2; kw...).series) == n - 3
        @test nrow(fit_wind(winds, gaps, monthly(obs); kw...).series) == 23

        # a large bias: the corrected fleet still matches the observed generation, with capacity factors within [0, 1]
        r = fit_wind(winds, cells, with_terms(obs; generation = 0.2 .* obs.generation); kw...)
        @test r.epsilon ≈ 0.2 rtol = 1e-10
        corrected = with_terms(winds; speed_scale = r.speed_scale)
        corrected.speed_offset .= r.speed_offset
        cf = capacity_factors(corrected, cells; kw...)
        @test all(0 .<= Matrix(cf[:, winds.name]) .<= 1)
        @test sum(fleet_mw(corrected, cells)) ≈ 0.2 * sum(obs.generation) rtol = 1e-6

        # the corrected speed stays non-negative: with a negative offset, hours in which a u + b < 0 give the smoothed
        # power curve's output at 0 m/s (about 1e-9), not a negative value or NaN
        below = DataFrame(time = t, generation = fleet_mw(with_terms(winds; speed_offset = -3.0), cells))
        r = fit_wind(winds, cells, below; method = :least_squares, kw...)
        @test r.speed_scale ≈ 1.0 atol = 1e-4
        @test r.speed_offset[1] ≈ -3.0 atol = 1e-3
        cf = capacity_factors(with_terms(winds; speed_scale = r.speed_scale, speed_offset = r.speed_offset[1]), cells;
                              kw...)
        calm = cells["w1"].wind_speed .< 2.9
        @test count(calm) > 100
        @test all(0 .<= cf.w1[calm] .< 1e-6)
        @test all(0 .<= Matrix(cf[:, winds.name]) .<= 1)
        cf = wind_capacity_factor(merge(copy(winds[1, :]), (speed_offset = -100.0,)), cells["w1"]; kw...)
        @test all(0 .<= cf .< 1e-6)

        # least squares keeps the terms within their bounds, and warns at a bound
        steep = DataFrame(time = t, generation = fleet_mw(with_terms(winds; speed_scale = 1.6), cells))
        r = @test_logs (:warn, r"speed_scale .* at a bound") match_mode = :any fit_wind(winds, cells, steep;
                                                                                         method = :least_squares,
                                                                                         scale_bounds = (0.5, 1.2),
                                                                                         kw...)
        @test 1.199 <= r.speed_scale <= 1.2
        @test -5 <= r.speed_offset[1] <= 5
    end
end
