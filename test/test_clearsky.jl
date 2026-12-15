@testset "clear-sky index" begin
    @testset "Haurwitz and hour means" begin
        @test clearsky_haurwitz(1.0) ≈ 1098 * exp(-0.057)
        @test clearsky_haurwitz(0.5) ≈ 549 * exp(-0.114)
        @test clearsky_haurwitz(0.0) == 0 && clearsky_haurwitz(-0.2) == 0
        @test hour_means([0, 2, 4, 6]) == [0.0, 1.0, 3.0, 5.0]
        gap = DateTime(2020, 2, 28, 22):Hour(1):DateTime(2020, 3, 1, 1)
        stamps = [gap[1:2]; gap[end - 1:end]]    # 29 February dropped
        @test hour_means([0, 2, 4, 6], stamps) == [0.0, 1.0, 4.0, 5.0]
        @test_throws ArgumentError hour_means([0, 2], stamps)
    end

    # two years at one place: GHI is clear-sky GHI times a kc that varies over days and weeks
    t = collect(DateTime(2018, 1, 1, 1):Hour(1):DateTime(2020, 1, 1))
    x = eachindex(t)
    kc = 0.15 .+ 0.85 .* (0.5 .+ 0.5 .* sin.(2π .* x ./ (24 * 3.3)) .* sin.(2π .* x ./ (24 * 7.9) .+ 1))
    cz = cosd.(sun_position(42.0, -76.0, t; offset = Minute(-30)).zenith)
    ghi = kc .* clearsky_haurwitz.(cz)

    @testset "kc table" begin
        k = kc_table(ghi, t, 42.0, -76.0)
        @test names(k) == ["time", "month", "cos_zenith", "clearsky", "ghi", "kc"]
        @test k.cos_zenith ≈ cz
        up = cz .>= 0.15
        @test k.kc[up] ≈ kc[up]
        @test all(isnan, k.kc[.!up])
        @test k.month == month.(t .- Minute(30))
        g = Vector{Union{Missing, Float64}}(ghi)
        g[findfirst(up)] = missing
        @test isnan(kc_table(g, t, 42.0, -76.0).kc[findfirst(up)])
        @test_throws ArgumentError kc_table(ghi[2:end], t, 42.0, -76.0)
    end

    # stations that see 0.9 times the product's kc, in other hours from the product's
    ref = kc_table(ghi, t, 42.0, -76.0)
    obs = kc_table(0.9 .* ghi[1:(end - 5000)], t[1:(end - 5000)], 42.0, -76.0)
    m = fit_kc_mapping(obs, ref)
    inside(v, k) = isfinite(k) && 0.17 <= k <= 0.98  # away from the ends of the distribution

    @testset "fit" begin
        @test size(m.observed) == (12, 99) && size(m.reference) == (12, 99)
        @test m.probs ≈ 0.01:0.01:0.99
        @test all(m.kc_max .<= 0.9 + 1e-12)
        @test all(abs.(m.low_sun .- 0.9) .< 0.01)
        # a centered three-month window: January pools December, January and February
        jan = filter(r -> r.month in (12, 1, 2) && isfinite(r.kc), obs).kc
        @test m.observed[1, :] ≈ quantile(jan, 0.01:0.01:0.99)
        m0 = fit_kc_mapping(obs, ref; window = 0)
        @test m0.observed[1, :] ≈ quantile(filter(r -> r.month == 1 && isfinite(r.kc), obs).kc, 0.01:0.01:0.99)
        @test_throws ArgumentError fit_kc_mapping(obs, ref; probs = [0.0, 0.5])
        @test_throws ArgumentError fit_kc_mapping(filter(r -> !(r.month in (5, 6, 7)), obs), ref)
    end

    @testset "quantile delta mapping" begin
        # on the reference itself, quantile mapping: 0.9 x
        c = apply_kc_mapping(m, ref.kc, ref.month)
        i = findall(inside.(c, ref.kc))
        @test maximum(abs.(c[i] .- 0.9 .* ref.kc[i])) < 0.02
        @test all(isnan, c[isnan.(ref.kc)])
        @test all(c[isfinite.(c)] .<= m.kc_max[ref.month[isfinite.(c)]])
        # a series 10 % clearer than the reference keeps its 10 % below the cap; plain quantile mapping would not
        c2 = apply_kc_mapping(m, 1.1 .* ref.kc, ref.month)
        j = findall(isfinite.(c) .& (1.1 .* c .< m.kc_max[ref.month] .- 0.01))
        @test c2[j] ≈ 1.1 .* c[j] rtol = 1e-8
        # a short series takes its quantile levels from the reference's
        q = m.reference[7, 50]
        @test apply_kc_mapping(m, [q], [7])[1] ≈ m.observed[7, 50] * q / m.reference[7, 50]
        @test_throws ArgumentError apply_kc_mapping(m, [0.5, 0.6], [7])
    end

    @testset "corrected GHI" begin
        g = correct_ghi(m, ghi, t, 42.0, -76.0)
        up, low, night = cz .>= 0.15, 0 .< cz .< 0.15, cz .<= 0
        i = findall(up .& inside.(g ./ clearsky_haurwitz.(cz), kc))
        @test maximum(abs.(g[i] ./ ghi[i] .- 0.9)) < 0.03
        @test g[low] ≈ ghi[low] .* m.low_sun[month.(t[low] .- Minute(30))]
        @test g[night] == ghi[night]
    end

    @testset "table round trip" begin
        tab = kc_mapping_table(m)
        @test nrow(tab) == 12 * 99
        @test names(tab) == ["month", "prob", "observed", "reference", "kc_max", "low_sun", "min_cos", "band_low",
                             "band_high", "window"]
        path = tempname() * ".csv"
        CSV.write(path, tab)
        back = KcMapping(CSV.read(path, DataFrame))
        for f in fieldnames(KcMapping)
            @test getfield(back, f) == getfield(m, f)
        end
        @test_throws ArgumentError KcMapping(filter(r -> r.month != 4, tab))
    end
end
