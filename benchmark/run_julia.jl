#!/usr/bin/env julia
# Times the Julia BenderWu implementation in exact-rational mode across the
# shared benchmark matrix and writes results to benchmark/results_julia.json.
#
# Usage:
#   julia --project=benchmark benchmark/run_julia.jl [--quick]

using BenchmarkTools
using BenderWu
using JSON3

include(joinpath(@__DIR__, "cases.jl"))

const QUICK = "--quick" in ARGS

# BenchmarkTools defaults: keep total time per case bounded so the rational
# sweeps stay tractable. Each case still gets multiple samples for a stable
# median.
BenchmarkTools.DEFAULT_PARAMETERS.seconds = 5.0
BenchmarkTools.DEFAULT_PARAMETERS.samples = 50

"""
Time `energy_coeffs(pot, ν, N)` for a Rational{BigInt} Potential, where N is
the highest power of g. Each sample builds a fresh Potential, so every call
recomputes from scratch like Mathematica's `BenderWu[…]`.
"""
function bench_case(c)
    coeffs = Rational{BigInt}.(c.vcoeffs)
    ν = c.nu
    N = c.N

    # Reference result for the validation pass.
    ε_ref = energy_coeffs(Potential(coeffs), ν, N)

    b = @benchmark energy_coeffs(Potential($coeffs), $ν, $N)

    return (
        potential = c.potential,
        nu = ν,
        N = N,
        time_ns_median = median(b.times),
        time_ns_min = minimum(b.times),
        samples = length(b.times),
        allocs = b.allocs,
        memory_bytes = b.memory,
        epsilons = [string(e) for e in ε_ref],
    )
end

function main()
    cs = cases(; quick = QUICK)
    println("Running ", length(cs), " Julia cases", QUICK ? " (quick mode)" : "", "...")
    results = []
    for (i, c) in enumerate(cs)
        print("[", i, "/", length(cs), "] ", c.potential, " ν=", c.nu,
              " N=", c.N, " ... ")
        flush(stdout)
        r = bench_case(c)
        push!(results, r)
        println(round(r.time_ns_median / 1e6, digits=3), " ms (median)")
    end

    machine = Dict(
        "julia_version" => string(VERSION),
        "cpu" => Sys.cpu_info()[1].model,
        "ncores" => Sys.CPU_THREADS,
        "os" => string(Sys.KERNEL),
        "arch" => string(Sys.ARCH),
    )

    out = Dict("machine" => machine, "results" => results)
    open(joinpath(@__DIR__, "results_julia.json"), "w") do io
        JSON3.pretty(io, out)
    end
    println("Wrote ", joinpath("benchmark", "results_julia.json"))
end

main()
