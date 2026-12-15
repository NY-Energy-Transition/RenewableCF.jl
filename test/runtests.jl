using RenewableCF
using CSV
using DataFrames
using Dates
using Statistics: quantile
using Test

const REFERENCE = joinpath(@__DIR__, "reference")

@testset "RenewableCF" begin
    include("test_sites.jl")
    include("test_grid.jl")
    include("test_wind.jl")
    include("test_solar.jl")
    include("test_clearsky.jl")
    include("test_capacity_factors.jl")
    include("test_calibration.jl")
end
