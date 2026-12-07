using Test
using BenderWu
using Base.Threads
using Aqua

# Energy corrections ε[l+1], l = 0:N, from Rayleigh–Schrödinger perturbation
# theory with harmonic-oscillator ladder matrix elements; independent of BW.
function rs_energies(vc, ν, N)
    ω = sqrt(2 * vc[1])
    # Each order raises the level by at most 3 (x³ at order 1), so every path
    # contributing to ε_N stays at or below level ν + 3N/2: truncation is exact.
    D = ν + 3N ÷ 2 + 1
    x(v) = [(k > 1 ? sqrt((k-1) / (2ω)) * v[k-1] : 0.0) +
            (k < D ? sqrt(k / (2ω)) * v[k+1] : 0.0) for k in 1:D]
    ψ = [zeros(D) for _ in 0:N]
    ψ[1][ν+1] = 1
    ε = zeros(N + 1)
    ε[1] = ω * (ν + 1/2)
    for l in 1:N
        r = zeros(D)
        for n in 1:min(l, length(vc) - 1)
            v = ψ[l-n+1]
            for _ in 1:n+2
                v = x(v)
            end
            r .+= vc[n+1] .* v
        end
        ε[l+1] = r[ν+1]
        for n in 1:l-1
            r .-= ε[n+1] .* ψ[l-n+1]
        end
        for k in 0:D-1
            k == ν || (ψ[l+1][k+1] = -r[k+1] / (ω * (k - ν)))
        end
    end
    return ε
end

@testset "BenderWu" begin

    pot = Potential([0.5, 0.0, 1.0])  # quartic oscillator: V = x²/2 + x⁴, ω = 1

    @testset "Constructor" begin
        # Validation: empty, nonpositive ω², non-real, abstract eltype, nonfinite,
        # overflowing ω, irrational rational ω.
        @test_throws ArgumentError Potential(Float64[])
        @test_throws ArgumentError Potential([0.0, 0.0, 1.0])
        @test_throws ArgumentError Potential([0//1, 0//1, 1//1])
        @test_throws ArgumentError Potential([-0.5, 0.0, 1.0])
        @test_throws ArgumentError Potential(ComplexF64[1.0 + 0im, 0.0, 1.0])
        @test_throws ArgumentError Potential(Real[1//2, 0, 1])   # issue #18
        @test_throws ArgumentError Potential(Rational[1//2, 0//1, 1//1])
        @test_throws ArgumentError Potential([0.5, NaN, 1.0])
        @test_throws ArgumentError Potential([0.5, 0.0, Inf])
        @test_throws ArgumentError Potential([1//2, 1//0, 1//1])
        @test_throws ArgumentError Potential([1e308, 0.0, 1.0])
        @test_throws ArgumentError Potential([1//3, 0//1, 1//1])
        @test_throws ArgumentError Potential([1//4, 0//1, 1//1])  # 2·(1/4) = 1/2
        # Normalization: Int → Float64, BigInt → BigFloat, Rational{Int} → Rational{BigInt}.
        pot_i = Potential([1, 0, 1])
        @test eltype(pot_i.vcoeffs) == Float64
        @test pot_i.ω ≈ √2
        @test eltype(Potential(big.([1, 0, 1])).vcoeffs) == BigFloat
        @test eltype(Potential([1//2, 0, 1]).vcoeffs) == Rational{BigInt}
        # The potential owns a copy of its coefficients, also for views.
        src = [0.5, 0.0, 1.0]
        pot_owned = Potential(src)
        src[3] = 5.0
        @test ε_l(pot_owned, 0, 2) == 0.75
        pot_v = Potential(@view src[1:end])
        @test pot_v.vcoeffs isa Vector{Float64} && pot_v.vcoeffs == src
        # Pairs: order-independent, duplicates accumulate without overflow.
        @test Potential([4 => 1.0, 2 => 0.5]).vcoeffs == [0.5, 0.0, 1.0]
        @test Potential([2 => 0.25, 2 => 0.25, 4 => 1.0]).vcoeffs == [0.5, 0.0, 1.0]
        @test Potential([2 => 1//2, 4 => typemax(Int)//1, 4 => 1//1]).vcoeffs[3] ==
              big(typemax(Int)) + 1
        @test_throws ArgumentError Potential(Pair{Int,Float64}[])
        @test_throws ArgumentError Potential([1 => 1.0, 2 => 0.5])
        @test_throws ArgumentError Potential(Pair{Int,Real}[2 => 1//2, 4 => 1])
    end

    @testset "Exact energies: analytic and literature values" begin
        pot_r = Potential([1//2, 0//1, 1//1])
        # ε₀ = ν + 1/2 and ε₂ = ⟨ν|x⁴|ν⟩ = (6ν² + 6ν + 3)/4.
        @test [ε_l(pot_r, ν, 0) for ν in 0:2] == [1//2, 3//2, 5//2]
        @test [ε_l(pot_r, ν, 2) for ν in 0:2] == [3//4, 15//4, 39//4]
        # Ground-state coefficients from Bender & Wu, Phys. Rev. D 7, 1620 (1973);
        # BW index l = 2k for the quartic. Order 14 also guards against overflow.
        @test find_epoly(pot_r,  8)[1] == -30885 // 128
        @test find_epoly(pot_r, 10)[1] == 916731 // 256
        @test find_epoly(pot_r, 12)[1] == -65518401 // 1024
        @test find_epoly(pot_r, 14)[1] == 2723294673 // 2048
    end

    @testset "First physical corrections for higher monomials" begin
        # l is the BW recursion index: a single x^p has its first correction at
        # l = p - 2. Mixed potentials break this: in x²/2 + x⁶ + x⁸ the x⁸ term
        # contributes at l = 6 although 6 mod 4 ≠ 0.
        pot6 = Potential([2 => 1//2, 6 => 1])
        pot8 = Potential([2 => 1//2, 8 => 1])
        pot68 = Potential([2 => 1//2, 6 => 1, 8 => 1])
        @test iszero(ε_l(pot6, 0, 2))
        @test ε_l(pot6, 0, 4) == 15//8
        @test all(iszero(ε_l(pot8, 0, l)) for l in (2, 4))
        @test ε_l(pot8, 0, 6) == 105//16
        @test ε_l(pot68, 0, 6) == 105//16
        @test find_epoly(pot6, 2) == zeros(Rational{BigInt}, 3)
        @test find_epoly(pot8, 4) == zeros(Rational{BigInt}, 4)
        # find_epoly samples ν = 0…3 at l = 4; ν = 4 checks the extrapolation.
        @test evaluate_epoly(4, find_epoly(pot6, 4)) == ε_l(pot6, 4, 4)
    end

    @testset "Pure harmonic potential at an excited level" begin
        # ω = 3/2; max_k is 0 for l > 0, but the ν = 3 boundary row is still written.
        pot_h = Potential([9//8])
        @test max_k(pot_h, 3, 4) == 0
        @test ε_l(pot_h, 3, 0) == 21//4
        @test iszero(ε_l(pot_h, 3, 2))
        Akl, ε = initialize_Akl_eps(pot_h, 3, 4)
        fill_Akl!(Akl, ε, pot_h, 3, 4)
        @test ε == [21//4, 0, 0, 0, 0]
        @test Akl[4, 1] == 1
    end

    @testset "Energies agree with independent Rayleigh–Schrödinger reference" begin
        # Issue #25: guards the recurrence kernels shared by both BW paths.
        # Covers excited levels, odd terms, sextic + octic, and ω = 2. Both
        # sides are Float64; measured relative errors are below 1e-15.
        N = 8
        for vc in ([0.5, 0.0, 1.0],
                   [2.0, 1/3, -1/5, 1/7, 1/11],
                   [0.5, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0]), ν in 0:3
            pot_v = Potential(vc)
            Akl, ε = initialize_Akl_eps(pot_v, ν, N)
            fill_Akl!(Akl, ε, pot_v, ν, N)
            @test all(isapprox(a, b; rtol = 1e-12)
                      for (a, b) in zip(ε, rs_energies(vc, ν, N)))
        end
    end

    @testset "fill_Akl! agrees exactly with recursive A_kl/ε_l" begin
        # One potential per order step d: harmonic (0), cubic+quartic (1),
        # quartic (2), quintic (3), sextic (4), sextic+octic (2 from {4, 6}).
        # Buffers are pre-filled with junk, so skipped cells must be reset to
        # zero. Also covers odd orders, vanishing BW orders and eigenstate_coeffs.
        pots = [
            [1//2],
            [1//2, 1//1, 1//1],
            [1//2, 0//1, 1//1],
            [1//2, 0//1, 0//1, 1//1],
            [1//2, 0//1, 0//1, 0//1, 1//1],
            [1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1],
        ]
        maxorder = 12
        for vc in pots, ν in 0:3
            pot_vc = Potential(vc)
            Akl, ε = initialize_Akl_eps(pot_vc, ν, maxorder)
            fill!(Akl, 7//1); fill!(ε, 7//1)
            fill_Akl!(Akl, ε, pot_vc, ν, maxorder)
            @test all(Akl[k+1, l+1] == A_kl(pot_vc, ν, k, l)
                      for k in 0:size(Akl, 1)-1, l in 0:maxorder)
            @test all(ε[l+1] == ε_l(pot_vc, ν, l) for l in 0:maxorder)
            @test eigenstate_coeffs(pot_vc, ν, maxorder) == Akl
        end
    end

    @testset "eigenstate_coeffs layout and element type" begin
        # Akl[k+1, l+1] = A_kl(pot, ν, k, l), sized like initialize_Akl_eps.
        for p in (pot, Potential([1//2, 0//1, 1//1]), Potential(BigFloat.([1//2, 0, 1])))
            Akl = eigenstate_coeffs(p, 2, 4)
            @test size(Akl) == (13, 5)
            @test eltype(Akl) == eltype(p.vcoeffs)
            @test Akl[1, 1] == -1//2   # Hermite-like zeroth-order column for ν = 2
            @test all(Akl[k+1, l+1] == A_kl(p, 2, k, l) for k in 0:12, l in 0:4)
        end
    end

    @testset "Recursive boundary values" begin
        # Documented boundary conditions on A_{k,l}^(ν); negative k and l are
        # valid boundary arguments of the recurrence.
        for ν in 0:3
            @test A_kl(pot, ν, ν, 0) == 1.0
            @test A_kl(pot, ν, ν + 1, 0) == 0.0
            @test A_kl(pot, ν, ν, 2) == 0.0
            @test A_kl(pot, ν, -1, 0) == 0.0
            @test A_kl(pot, ν, 0, -1) == 0.0
            @test A_kl(pot, ν, max_k(pot, ν, 2) + 1, 2) == 0.0
        end
        @test max_k(pot, 2, 0) == 2
        @test max_k(pot, 2, 2) == 6
        @test iszero(ε_l(pot, 2, 3))
        @test iszero(ε_l(Potential([0.5, 1.0, 1.0]), 2, 3))
    end

    @testset "Negative levels and orders are rejected" begin
        # Issue #20: public queries validate ν and orders before any shortcut.
        @test_throws ArgumentError ε_l(pot, -1, 0)
        @test_throws ArgumentError ε_l(pot, 0, -1)
        @test_throws ArgumentError ε_l(pot, 0, -2)
        @test_throws ArgumentError A_kl(pot, -1, 0, 0)
        @test_throws ArgumentError max_k(pot, -1, 2)
        @test_throws ArgumentError max_k(pot, 0, -2)
        @test_throws ArgumentError find_epoly(pot, -1)
        @test_throws ArgumentError find_epoly(pot, -2)
        @test_throws ArgumentError initialize_Akl_eps(pot, -1, 4)
    end

    @testset "find_epoly and evaluate_epoly" begin
        # Coefficient recovery is ill-conditioned, so round trips at integer ν
        # do not test accuracy; compare every coefficient with the exact result.
        # The mixed x³ + x⁴ case is the worse-conditioned one.
        for (v, l) in [([1//2, 0//1, 1//1], 30), ([1//2, 1//1, 1//1], 20)]
            e_r  = find_epoly(Potential(v), l)
            e_bf = setprecision(BigFloat, 256) do
                find_epoly(Potential(BigFloat.(v)), l)
            end
            @test eltype(e_bf) == BigFloat
            @test length(e_bf) == length(e_r)
            @test all(isapprox(a, BigFloat(b); rtol = BigFloat(10)^-30)
                      for (a, b) in zip(e_bf, e_r))
        end
        # Float64 is adequate at low order (measured worst error ≈ 1e-12).
        e_f = find_epoly(pot, 10)
        e_r = find_epoly(Potential([1//2, 0//1, 1//1]), 10)
        @test length(e_f) == length(e_r)
        @test all(isapprox(a, Float64(b); rtol = 1e-10) for (a, b) in zip(e_f, e_r))

        # Layout and element type for every supported numeric type.
        @test find_epoly(pot, 0) ≈ [0.5, 1.0]
        for p in (pot, Potential([1//2, 0//1, 1//1]), Potential(BigFloat.([1//2, 0, 1])))
            T = eltype(p.vcoeffs)
            # ε₂(ν) = 3/4 + 3ν/2 + 3ν²/2, also at a non-integer level.
            epoly = find_epoly(p, 2)
            @test epoly == [3//4, 3//2, 3//2]
            @test evaluate_epoly(2, epoly) isa T
            @test evaluate_epoly(T(1//2), epoly) == 15//8
            # Odd orders are exact zeros sized like the even layout (order ÷ 2 + 2).
            odd = find_epoly(p, 5)
            @test odd == zeros(T, 4) && eltype(odd) == T
        end
        @test_throws ArgumentError evaluate_epoly(0, Float64[])
        @test (@test_deprecated find_epoly(2, pot)) == find_epoly(pot, 2)
    end

    @testset "Certified multimodular energies" begin
        # Rational potentials take the modular path; it must reproduce the
        # Rational{BigInt} recurrence exactly. Covers every order step, odd
        # terms, negative and fractional coefficients, ω = 3/2 and ω = 2.
        pots = [
            [1//2],
            [1//2, 1//1, 1//1],
            [1//2, 0//1, 0//1, 1//1],
            [1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1],
            [9//8, 1//3, -2//7],
            [2//1, 0//1, 1//5, -1//3, 1//11],
        ]
        for vc in pots
            pot_vc = Potential(vc)
            for ν in 0:3
                Akl, ε = initialize_Akl_eps(pot_vc, ν, 12)
                fill_Akl!(Akl, ε, pot_vc, ν, 12)
                @test energy_coeffs(pot_vc, ν, 12) == ε
            end
            @test all(find_epoly(pot_vc, l) == BenderWu._epoly_sampled(pot_vc, l) for l in 2:2:10)
        end
        # Other element types return what fill_Akl! fills.
        Akl, ε = initialize_Akl_eps(pot, 2, 10)
        fill_Akl!(Akl, ε, pot, 2, 10)
        @test energy_coeffs(pot, 2, 10) == ε
        @test_throws ArgumentError energy_coeffs(pot, -1, 4)
        @test_throws ArgumentError energy_coeffs(pot, 0, -1)

        # Values that agree with a small wrong answer modulo the first primes
        # (ε₂ = Q + 1/2 ≡ 1/2) must still come out exact.
        Q = prod(big(BenderWu._prime(i)) for i in 1:12)
        @test energy_coeffs(Potential([1//2, 0//1, (4Q + 2)//3]), 0, 2)[3] == Q + 1//2
        @test find_epoly(Potential([1//2, 0//1, 4Q//3]), 2) == Q .* [1, 2, 2]

        # Primes dividing a denominator or ω are skipped.
        p = big(BenderWu._prime(1))
        for vc in ([1//2, 0//1, 1//p], [p^2//2, 0//1, 1//1], [1//(2p^2), 0//1, 1//1])
            pot_p = Potential(vc)
            Akl, ε = initialize_Akl_eps(pot_p, 1, 6)
            fill_Akl!(Akl, ε, pot_p, 1, 6)
            @test energy_coeffs(pot_p, 1, 6) == ε
            @test find_epoly(pot_p, 4) == BenderWu._epoly_sampled(pot_p, 4)
        end

        # The folded reduction agrees with division over the full UInt128 range.
        for i in (1, 100, 2000)
            q = BenderWu._prime(i)
            xs = [typemax(UInt128), UInt128(q - 1)^2, UInt128(q), zero(UInt128),
                  rand(UInt128, 200)...]
            @test all(BenderWu._reduce(x, q) == x % q for x in xs)
        end
    end

    @testset "epoly_taylor_derivatives" begin
        # ds[k] = k! · c_k; k ≥ 20 switches to BigInt factorials.
        epoly = [big(c)//1 for c in 1:22]
        @test epoly_taylor_derivatives(epoly) == [factorial(big(k)) * (k + 1) for k in 1:21]
        @test_throws ArgumentError epoly_taylor_derivatives(Float64[])
    end

    @testset "clear_cache! empties the caches" begin
        pot_x = Potential([0.5, 0.0, 1.0])
        ε_l(pot_x, 0, 4)
        @test !isempty(pot_x._εl_cache) && !isempty(pot_x._Akl_cache)
        @test clear_cache!(pot_x) === pot_x
        @test isempty(pot_x._εl_cache) && isempty(pot_x._Akl_cache)
        @test ε_l(pot_x, 0, 4) ≈ ε_l(pot, 0, 4)
    end

    @testset "BigFloat potential is bound to its construction context" begin
        # Issues #7 and #21: cached values and ω must not leak across precisions.
        pot_64 = setprecision(64) do
            p = Potential(BigFloat.([0.5, 0.0, 1.0]))
            ε_l(p, 0, 4)
            p
        end
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_64, 0, 4)
            @test_throws ArgumentError A_kl(pot_64, 0, 2, 2)
            @test_throws ArgumentError fill_Akl!(initialize_Akl_eps(pot_64, 0, 4)..., pot_64, 0, 4)
            @test_throws ArgumentError eigenstate_coeffs(pot_64, 0, 4)
            @test_throws ArgumentError find_epoly(pot_64, 4)
            @test_throws ArgumentError find_epoly(pot_64, 3)
            @test precision(ε_l(Potential(BigFloat.([0.5, 0.0, 1.0])), 0, 4)) == 256
            # Fixed-precision types have no context to bind to.
            @test ε_l(pot, 0, 2) == 3/4
        end
        # BigInt inputs promoted to BigFloat bind to the same context.
        pot_bigint = setprecision(() -> Potential(big.([1, 0, 1])), 64)
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_bigint, 0, 2)
        end
        # Clearing the cache does not rebind ω (non-unit ω).
        pot_ω = setprecision(() -> Potential(BigFloat.([1.0, 0.0, 1.0])), 64)
        clear_cache!(pot_ω)
        setprecision(64) do
            @test precision(ε_l(pot_ω, 0, 4)) == 64
            @test precision(pot_ω.ω) == 64
        end
        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        setrounding(BigFloat, RoundUp) do
            @test_throws ArgumentError ε_l(pot_bf, 0, 2)
            @test_throws ArgumentError find_epoly(pot_bf, 3)
        end
    end

    @testset "Thread-safe cache (shared Potential, many threads)" begin
        # Race-detection smoke test (CI runs with 2 threads): without the
        # ReentrantLock, concurrent get! corrupts the Dict.
        pot_t = Potential([0.5, 0.0, 1.0])
        expected = [ε_l(Potential([0.5, 0.0, 1.0]), ν, 2*l) for ν in 0:3, l in 0:5]
        results = Array{Float64}(undef, 4, 6, 32)
        @threads for trial in 1:32
            for ν in 0:3, l in 0:5
                results[ν+1, l+1, trial] = ε_l(pot_t, ν, 2*l)
            end
        end
        @test all(results[:, :, trial] == expected for trial in 1:32)
    end

    @testset "fill_Akl! buffers" begin
        # Issue #4: reusing buffers from ν = 2 for ν = 0 left stale entries.
        # A larger buffer reused across a change of potential, level and order
        # matches a fresh run in the computed region and is zero elsewhere.
        pot_big = Potential([0.5, 1.0, 1.0])
        Akl, ε_arr = initialize_Akl_eps(pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot, 1, 4)
        Akl1, ε1 = initialize_Akl_eps(pot, 1, 4)
        fill_Akl!(Akl1, ε1, pot, 1, 4)
        rows, cols = size(Akl1)
        @test Akl[1:rows, 1:cols] == Akl1
        @test ε_arr[1:cols] == ε1
        @test all(iszero, Akl[rows+1:end, :]) && all(iszero, Akl[:, cols+1:end])
        @test all(iszero, ε_arr[cols+1:end])

        # Invalid buffers throw before any write (issues #19, #44).
        Akl, ε_arr = initialize_Akl_eps(pot, 1, 4)
        Akl .= 7.0
        ε_arr .= 7.0
        Akl_copy, ε_copy = copy(Akl), copy(ε_arr)
        rows, cols = size(Akl)
        @test_throws DimensionMismatch fill_Akl!(Akl[1:rows-1, :], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl[:, 1:cols-1], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl, ε_arr[1:cols-1], pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, -1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, 1, -2)
        @test_throws ArgumentError fill_Akl!(Akl, view(Akl, 1, :), pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, Float32.(ε_arr), pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Float32.(Akl), ε_arr, pot, 1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, Potential([1//2, 0//1, 1//1]), 1, 4)
        A3 = fill(7.0, size(Akl)..., 2)
        @test_throws MethodError fill_Akl!(A3, ε_arr, pot, 1, 4)
        @test all(==(7.0), A3)
        @test Akl == Akl_copy
        @test ε_arr == ε_copy
    end

    @testset "Aqua quality assurance" begin
        Aqua.test_all(BenderWu)
    end

    # Nested testsets share this scope: assigning `pot` inside one rebinds the fixture.
    @test pot.vcoeffs == [0.5, 0.0, 1.0] && eltype(pot.vcoeffs) == Float64

end
