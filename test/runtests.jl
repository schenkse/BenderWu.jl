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

    @testset "Zeroth-order energy (harmonic)" begin
        # ε_l(pot, ν, 0) = ω*(ν + 1/2) = ν + 0.5
        @test ε_l(pot, 0, 0) ≈ 0.5
        @test ε_l(pot, 1, 0) ≈ 1.5
        @test ε_l(pot, 3, 0) ≈ 3.5
    end

    @testset "Odd perturbation orders vanish" begin
        @test iszero(ε_l(pot, 0, 1))
        @test iszero(ε_l(pot, 2, 3))
    end

    @testset "First perturbative correction (order l=2)" begin
        # Analytical result: ⟨ν|x⁴|ν⟩ = (6ν² + 6ν + 3) / 4
        @test ε_l(pot, 0, 2) ≈ 3/4
        @test ε_l(pot, 1, 2) ≈ 15/4
        @test ε_l(pot, 2, 2) ≈ 39/4
    end

    @testset "evaluate_epoly round-trips find_epoly" begin
        epoly = find_epoly(pot, 2)
        @test evaluate_epoly(0, epoly) ≈ ε_l(pot, 0, 2)
        @test evaluate_epoly(1, epoly) ≈ ε_l(pot, 1, 2)
        @test evaluate_epoly(2, epoly) ≈ ε_l(pot, 2, 2)
        # Output element type must match the polynomial's element type
        @test evaluate_epoly(2, epoly) isa Float64
        epoly_bf = find_epoly(Potential(BigFloat.([0.5, 0.0, 1.0])), 2)
        @test evaluate_epoly(2, epoly_bf) isa BigFloat
        epoly_r = find_epoly(Potential([1//2, 0//1, 1//1]), 2)
        @test evaluate_epoly(2, epoly_r) isa Rational{BigInt}
    end

    @testset "evaluate_epoly at non-integer levels" begin
        # ε₂(ν) = 3/4 + 3ν/2 + 3ν²/2, so ε₂(1/2) = 15/8
        epoly_r = find_epoly(Potential([1//2, 0//1, 1//1]), 2)
        @test evaluate_epoly(1//2, epoly_r) == 15//8
        @test evaluate_epoly(0.5, find_epoly(pot, 2)) ≈ 15/8
    end

    @testset "Float64 and BigFloat caches are independent" begin
        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        @test ε_l(pot_bf, 0, 2) ≈ big(3)/4
        @test ε_l(pot_bf, 1, 2) ≈ big(15)/4
        # Ensure the Float64 cache is unaffected
        @test ε_l(pot, 0, 2) ≈ 3/4
    end

    @testset "fill_Akl! matches recursive ε_l" begin
        # Iterative and recursive implementations must agree on energy corrections
        for ν in 0:3
            maxorder = 4
            Akl, ε_arr = initialize_Akl_eps(pot, ν, maxorder)
            fill_Akl!(Akl, ε_arr, pot, ν, maxorder)
            for l in 0:maxorder
                @test ε_arr[l+1] ≈ ε_l(pot, ν, l)
            end
        end
    end

    @testset "epoly_taylor_derivatives" begin
        # For quartic V = x²/2 + x⁴, the order-2 energy polynomial is
        # ε^(2)(ν) = (6ν² + 6ν + 3)/4 = (3/2)ν² + (3/2)ν + 3/4
        # so epoly = [3/4, 3/2, 3/2] and the derivatives at ν=0 are:
        # ds[1] = 1! * (3/2) = 1.5  (first derivative at ν=0)
        # ds[2] = 2! * (3/2) = 3.0  (second derivative at ν=0)
        epoly = find_epoly(pot, 2)
        ds = epoly_taylor_derivatives(epoly)
        @test length(ds) == length(epoly) - 1
        @test ds[1] ≈ 1.5
        @test ds[2] ≈ 3.0
    end

    @testset "Empty epoly throws ArgumentError" begin
        # Without the guard, both fall through to `typeof(epoly[1])` and emit
        # a confusing BoundsError. Empty input is invalid; surface it clearly.
        @test_throws ArgumentError evaluate_epoly(0, Float64[])
        @test_throws ArgumentError epoly_taylor_derivatives(Float64[])
    end

    @testset "Constructor input validation" begin
        @test_throws ArgumentError Potential(Float64[])
        @test_throws ArgumentError Potential([0.0, 0.0, 1.0])   # no x² term
        @test_throws ArgumentError Potential([-0.5, 0.0, 1.0])  # negative ω²
        @test_throws ArgumentError Potential([0//1, 0//1, 1//1])
        # Non-real eltypes are rejected upfront with a clear ArgumentError
        # rather than a downstream MethodError on `>`.
        @test_throws ArgumentError Potential(ComplexF64[1.0 + 0im, 0.0, 1.0])
        # Integer coefficients are promoted with float(T).
        pot_i = Potential([1, 0, 1])
        @test eltype(pot_i.vcoeffs) == Float64
        @test pot_i.ω ≈ √2
        @test eltype(Potential(big.([1, 0, 1])).vcoeffs) == BigFloat
        # Nonfinite coefficients, and an ω that overflows, are rejected.
        @test_throws ArgumentError Potential([Inf, 0.0, 1.0])
        @test_throws ArgumentError Potential([0.5, NaN, 1.0])
        @test_throws ArgumentError Potential([0.5, 0.0, Inf])
        @test_throws ArgumentError Potential([1//2, 1//0, 1//1])
        @test_throws ArgumentError Potential([1e308, 0.0, 1.0])
    end

    @testset "Abstract coefficient eltypes are rejected" begin
        # Issue #18: abstract eltypes bypass Rational{BigInt} promotion and
        # BigFloat context binding, so the constructor rejects them.
        @test_throws ArgumentError Potential(Real[1//2, 0, 1])
        @test_throws ArgumentError Potential(Rational[1//2, 0//1, 1//1])
        @test_throws ArgumentError Potential(Real[BigFloat(1)/2, BigFloat(0), BigFloat(1)])
        @test_throws ArgumentError Potential(Pair{Int,Real}[2 => 1//2, 4 => 1])
        # Mixed literals promote to a concrete eltype and still work.
        @test eltype(Potential([1//2, 0, 1]).vcoeffs) == Rational{BigInt}
        @test eltype(Potential([2 => 1//2, 4 => 1]).vcoeffs) == Rational{BigInt}
    end

    @testset "Potential owns its coefficients" begin
        src = [0.5, 0.0, 1.0]
        pot_owned = Potential(src)
        @test pot_owned.vcoeffs !== src
        src[1] = 2.0
        src[3] = 5.0
        @test ε_l(pot_owned, 0, 2) == 0.75
        @test pot_owned.ω == 1.0
        # AbstractVector inputs (views, ranges) are collected into a Vector.
        v = @view src[1:end]
        pot_v = Potential(v)
        @test pot_v.vcoeffs !== src
        @test pot_v.vcoeffs == src
        @test pot_v.vcoeffs isa Vector{Float64}
    end

    @testset "Pure harmonic potential" begin
        # No perturbation terms: all higher-order corrections vanish, only
        # ε_l(pot, ν, 0) = ω*(ν + 1/2) is non-zero.
        pot_h = Potential([0.5])  # V = x²/2, ω = 1
        for ν in 0:5
            @test ε_l(pot_h, ν, 0) ≈ ν + 0.5
            @test iszero(ε_l(pot_h, ν, 2))
            @test iszero(ε_l(pot_h, ν, 4))
        end
        # fill_Akl! must not go out of bounds for ν ≥ 3 where max_k(·, l>0) = 0
        for ν in 0:5
            maxorder = 4
            Akl, ε_arr = initialize_Akl_eps(pot_h, ν, maxorder)
            fill_Akl!(Akl, ε_arr, pot_h, ν, maxorder)
            @test ε_arr[1] ≈ ν + 0.5
            for l in 1:maxorder
                @test iszero(ε_arr[l+1])
            end
        end
    end

    @testset "Rational arithmetic (exact results)" begin
        pot_r = Potential([1//2, 0//1, 1//1])
        # Integer-typed rationals are auto-promoted to Rational{BigInt}
        @test eltype(pot_r.vcoeffs) == Rational{BigInt}
        @test ε_l(pot_r, 0, 0) == 1//2
        @test ε_l(pot_r, 1, 0) == 3//2
        @test ε_l(pot_r, 0, 2) == 3//4
        @test ε_l(pot_r, 1, 2) == 15//4
        @test ε_l(pot_r, 2, 2) == 39//4
        # Order 14 must complete without OverflowError
        epoly14 = find_epoly(pot_r, 14)
        @test length(epoly14) == 9
        # Ground-state (ν=0) corrections of V = x²/2 + x⁴ are tabulated in
        # Bender & Wu, Phys. Rev. D 7, 1620 (1973). With BW recursion index
        # l = k·L (L=2 for quartic), l=14 is physical order 7.
        # Pin several literature coefficients via the constant term of
        # find_epoly(pot_r, l), which equals ε_l(pot_r, 0, l).
        @test find_epoly(pot_r,  8)[1] == -30885 // 128
        @test find_epoly(pot_r, 10)[1] == 916731 // 256
        @test find_epoly(pot_r, 12)[1] == -65518401 // 1024
        @test epoly14[1]               == 2723294673 // 2048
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
            ref = rs_energies(vc, ν, N)
            for l in 0:N
                @test ε[l+1] ≈ ref[l+1] rtol = 1e-12
            end
        end
    end

    @testset "A_kl boundary values" begin
        # Documented boundary conditions on A_{k,l}^(ν).
        for ν in 0:3
            # Normalisation at order 0.
            @test A_kl(pot, ν, ν, 0) == 1.0
            # k > ν vanishes at order 0.
            for k in ν+1:ν+3
                @test A_kl(pot, ν, k, 0) == 0.0
            end
            # k = ν vanishes at every higher order.
            for l in 1:4
                @test A_kl(pot, ν, ν, l) == 0.0
            end
            # k < 0 and l < 0 vanish.
            @test A_kl(pot, ν, -1, 0) == 0.0
            @test A_kl(pot, ν, 0, -1) == 0.0
            # k > K_l^(ν) vanishes.
            @test A_kl(pot, ν, max_k(pot, ν, 2) + 1, 2) == 0.0
        end
    end

    @testset "Negative levels and orders are rejected" begin
        # Issue #20: public queries validate ν and orders before any shortcut.
        # A_kl keeps accepting negative k and l (see "A_kl boundary values").
        @test_throws ArgumentError ε_l(pot, -1, 0)
        @test_throws ArgumentError ε_l(pot, 0, -2)
        @test_throws ArgumentError ε_l(pot, 0, -1)
        @test_throws ArgumentError A_kl(pot, -1, 0, 0)
        @test_throws ArgumentError max_k(pot, -1, 2)
        @test_throws ArgumentError max_k(pot, 0, -2)
        for order in (-1, -2, -4)
            @test_throws ArgumentError find_epoly(pot, order)
        end
        @test max_k(pot, 0, 0) == 0
        @test find_epoly(pot, 0) ≈ [0.5, 1.0]
    end

    @testset "BW recursion index l=2 vanishes for sextic/octic" begin
        # l is the BW recursion index, not the physical perturbation order.
        # With a single anharmonic monomial x^p, L = p-2 and ε_l = 0 whenever
        # l mod L ≠ 0.
        # Sextic: L=4 — l=2 vanishes, l=4 is the first physical correction.
        # Octic:  L=6 — l=2 and l=4 vanish, l=6 is the first correction.
        # Mixed potentials break this: in x²/2 + x⁶ + x⁸ the x⁸ term gives
        # ε_6 = ⟨0|x⁸|0⟩ although 6 mod 4 ≠ 0.
        pot6 = Potential([0.5, 0.0, 0.0, 0.0, 1.0])
        pot8 = Potential([0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
        for ν in 0:3
            @test iszero(ε_l(pot6, ν, 2))
            @test iszero(ε_l(pot8, ν, 2))
            @test iszero(ε_l(pot8, ν, 4))
        end
        @test !iszero(ε_l(pot6, 0, 4))
        @test !iszero(ε_l(pot8, 0, 6))
        @test ε_l(Potential([1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1]), 0, 6) == 105//16
    end

    @testset "find_epoly coefficients agree with exact Rational results" begin
        # Coefficient recovery is ill-conditioned, so round trips at integer ν
        # do not test accuracy; compare every coefficient with the exact result.
        # The mixed x³ + x⁴ case is the worse-conditioned one.
        for (v, l) in [([1//2, 0//1, 1//1], 10),
                       ([1//2, 0//1, 1//1], 30),
                       ([1//2, 1//1, 1//1], 20)]
            e_r  = find_epoly(Potential(v), l)
            e_bf = setprecision(BigFloat, 256) do
                find_epoly(Potential(BigFloat.(v)), l)
            end
            @test eltype(e_bf) == BigFloat
            @test length(e_bf) == length(e_r)
            for (a, b) in zip(e_bf, e_r)
                @test isapprox(a, BigFloat(b); rtol = BigFloat(10)^-30)
            end
        end

        # Float64 is adequate at low order (measured worst error ≈ 1e-12).
        e_f = find_epoly(Potential([0.5, 0.0, 1.0]), 10)
        e_r = find_epoly(Potential([1//2, 0//1, 1//1]), 10)
        for (a, b) in zip(e_f, e_r)
            @test isapprox(a, Float64(b); rtol = 1e-10)
        end
    end

    @testset "clear_cache! empties the caches" begin
        pot_x = Potential([0.5, 0.0, 1.0])
        ε_l(pot_x, 0, 4)
        A_kl(pot_x, 1, 3, 2)
        @test !isempty(pot_x._εl_cache)
        @test !isempty(pot_x._Akl_cache)
        @test clear_cache!(pot_x) === pot_x
        @test isempty(pot_x._εl_cache)
        @test isempty(pot_x._Akl_cache)
        # Results must still be reproducible after clearing.
        @test ε_l(pot_x, 0, 4) ≈ ε_l(Potential([0.5, 0.0, 1.0]), 0, 4)
    end

    @testset "BigFloat potential is bound to its construction precision" begin
        # Issue #7: cached values and ω must not leak across precisions.
        pot_64 = setprecision(64) do
            p = Potential(BigFloat.([0.5, 0.0, 1.0]))
            ε_l(p, 0, 4)
            p
        end
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_64, 0, 4)
            @test_throws ArgumentError A_kl(pot_64, 0, 2, 2)
            @test_throws ArgumentError fill_Akl!(initialize_Akl_eps(pot_64, 0, 4)..., pot_64, 0, 4)
            @test_throws ArgumentError find_epoly(pot_64, 4)
            @test_throws ArgumentError eigenstate_coeffs(pot_64, 0, 4)
            @test precision(ε_l(Potential(BigFloat.([0.5, 0.0, 1.0])), 0, 4)) == 256
        end

        # BigInt inputs promoted to BigFloat bind to the same context.
        pot_bigint = setprecision(64) do
            p = Potential(big.([1, 0, 1]))
            @test ε_l(p, 0, 2) ≈ BigFloat(3)/8
            Akl, ε = initialize_Akl_eps(p, 0, 2)
            fill_Akl!(Akl, ε, p, 0, 2)
            @test ε[3] ≈ ε_l(p, 0, 2)
            p
        end
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_bigint, 0, 2)
        end

        # Clearing the cache does not rebind ω (non-unit ω).
        pot_ω = setprecision(() -> Potential(BigFloat.([1.0, 0.0, 1.0])), 64)
        clear_cache!(pot_ω)
        setprecision(256) do
            @test_throws ArgumentError ε_l(pot_ω, 0, 4)
        end
        setprecision(64) do
            @test precision(ε_l(pot_ω, 0, 4)) == 64
            @test precision(pot_ω.ω) == 64
        end

        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        setrounding(BigFloat, RoundUp) do
            @test_throws ArgumentError ε_l(pot_bf, 0, 2)
        end

        # Fixed-precision types have no context to bind to.
        setprecision(256) do
            @test ε_l(pot, 0, 2) ≈ 3/4
        end
    end

    @testset "find_epoly checks the BigFloat context at odd orders" begin
        # Issue #21: the odd-order zero shortcut must not skip the context check.
        pot_64 = setprecision(() -> Potential(BigFloat.([0.5, 0.0, 1.0])), 64)
        setprecision(256) do
            @test_throws ArgumentError find_epoly(pot_64, 3)
        end
        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        setrounding(BigFloat, RoundUp) do
            @test_throws ArgumentError find_epoly(pot_bf, 3)
        end
        e3 = setprecision(() -> find_epoly(pot_64, 3), 64)
        @test e3 == zeros(BigFloat, 3)
        @test eltype(e3) == BigFloat
    end

    @testset "ε_l memoization: repeated calls hit the cache" begin
        # Reaches into the private _εl_cache to assert the memoization
        # contract: calling ε_l with identical arguments must not grow the
        # cache after the first call. Tied to A2's lock-guarded get!.
        pot_c = Potential([0.5, 0.0, 1.0])
        ε_l(pot_c, 0, 4)
        n_before = length(pot_c._εl_cache)
        for _ in 1:5
            ε_l(pot_c, 0, 4)
        end
        @test length(pot_c._εl_cache) == n_before
    end

    @testset "Sextic potential (V = x²/2 + x⁶)" begin
        pot6 = Potential([0.5, 0.0, 0.0, 0.0, 1.0])
        # find_epoly + evaluate_epoly must round-trip ε_l for several (ν, l).
        for l in (0, 2, 4)
            epoly = find_epoly(pot6, l)
            for ν in 0:3
                @test evaluate_epoly(ν, epoly) ≈ ε_l(pot6, ν, l)
            end
        end
        # Iterative path must match recursive path.
        maxorder = 4
        for ν in 0:3
            Akl, ε_arr = initialize_Akl_eps(pot6, ν, maxorder)
            fill_Akl!(Akl, ε_arr, pot6, ν, maxorder)
            for l in 0:maxorder
                @test ε_arr[l+1] ≈ ε_l(pot6, ν, l)
            end
        end
    end

    @testset "Octic potential (V = x²/2 + x⁸)" begin
        pot8 = Potential([0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
        for l in (0, 2, 4)
            epoly = find_epoly(pot8, l)
            for ν in 0:2
                @test evaluate_epoly(ν, epoly) ≈ ε_l(pot8, ν, l)
            end
        end
    end

    @testset "Mixed-parity potential (V = x²/2 + x³ + x⁴)" begin
        # Highest power must be even (physics); odd-power *terms* are allowed.
        # Leading non-zero perturbation index is L=1, exercising a different
        # branch of max_k than the quartic (where L=2).
        pot_m = Potential([0.5, 1.0, 1.0])
        maxorder = 4
        for ν in 0:3
            Akl, ε_arr = initialize_Akl_eps(pot_m, ν, maxorder)
            fill_Akl!(Akl, ε_arr, pot_m, ν, maxorder)
            for l in 0:maxorder
                @test ε_arr[l+1] ≈ ε_l(pot_m, ν, l)
            end
        end
        # Odd orders still vanish identically.
        @test iszero(ε_l(pot_m, 0, 1))
        @test iszero(ε_l(pot_m, 2, 3))
    end

    @testset "Thread-safe cache (shared Potential, many threads)" begin
        # Race-detection smoke test: hammer ε_l from many threads on a shared
        # Potential. Without the ReentrantLock this corrupts the get! Dict and
        # surfaces as wrong values or rare exceptions.
        pot_t = Potential([0.5, 0.0, 1.0])
        expected = [ε_l(Potential([0.5, 0.0, 1.0]), ν, 2*l) for ν in 0:3, l in 0:5]
        results = Array{Float64}(undef, 4, 6, 32)
        @threads for trial in 1:32
            for ν in 0:3, l in 0:5
                results[ν+1, l+1, trial] = ε_l(pot_t, ν, 2*l)
            end
        end
        for trial in 1:32, ν in 0:3, l in 0:5
            @test results[ν+1, l+1, trial] == expected[ν+1, l+1]
        end
    end

    @testset "Potential(pairs) constructor" begin
        # Equivalent to the quartic Potential([0.5, 0.0, 1.0]).
        pot_p = Potential([2 => 0.5, 4 => 1.0])
        @test pot_p.vcoeffs == [0.5, 0.0, 1.0]
        @test ε_l(pot_p, 0, 2) ≈ 3/4
        @test ε_l(pot_p, 1, 2) ≈ 15/4
        # Order of pairs and gaps in powers should not matter.
        @test Potential([4 => 1.0, 2 => 0.5]).vcoeffs == [0.5, 0.0, 1.0]
        # Duplicate powers accumulate.
        @test Potential([2 => 0.25, 2 => 0.25, 4 => 1.0]).vcoeffs == [0.5, 0.0, 1.0]
        # Fixed-width rationals are summed in Rational{BigInt}, so no overflow.
        @test Potential([2 => 1//2, 4 => typemax(Int)//1, 4 => 1//1]).vcoeffs[3] ==
              big(typemax(Int)) + 1
        # Validation errors.
        @test_throws ArgumentError Potential(Pair{Int,Float64}[])
        @test_throws ArgumentError Potential([1 => 1.0, 2 => 0.5])  # x¹ term
        @test_throws ArgumentError Potential([2 => -0.5, 4 => 1.0]) # bad ω
    end

    @testset "Iterative path with Potential(pairs) constructor" begin
        # fill_Akl! must agree with recursive ε_l when the Potential was built
        # from the pairs constructor (covers the iterative path on a non-Vector
        # construction route).
        pot_p = Potential([2 => 0.5, 4 => 1.0])
        maxorder = 6
        for ν in 0:3
            Akl, ε_arr = initialize_Akl_eps(pot_p, ν, maxorder)
            fill_Akl!(Akl, ε_arr, pot_p, ν, maxorder)
            for l in 0:maxorder
                @test ε_arr[l+1] ≈ ε_l(pot_p, ν, l)
            end
        end
    end

    @testset "eigenstate_coeffs returns the A_kl matrix" begin
        # Thin wrapper over initialize_Akl_eps + fill_Akl!. Must match the
        # iterative-path layout exactly: Akl[k+1, l+1] = A_kl(pot, ν, k, l).
        maxorder = 4
        for ν in 0:3
            Akl = eigenstate_coeffs(pot, ν, maxorder)
            # Size matches initialize_Akl_eps.
            kmax = max(ν, max_k(pot, ν, maxorder))
            @test size(Akl) == (kmax + 3, maxorder + 1)
            # Normalisation: the k = ν entry of the zeroth-order column is 1.
            @test Akl[ν+1, 1] == 1.0
            # Full agreement with the recursive path on every (k, l) cell —
            # this also implicitly covers the Hermite-like structure of the
            # zeroth-order column for ν ≥ 2.
            for l in 0:maxorder, k in 0:kmax
                @test Akl[k+1, l+1] ≈ A_kl(pot, ν, k, l)
            end
        end

        # Element type follows eltype(pot.vcoeffs).
        @test eltype(eigenstate_coeffs(pot, 0, 2)) == Float64
        pot_bf = Potential(BigFloat.([0.5, 0.0, 1.0]))
        @test eltype(eigenstate_coeffs(pot_bf, 0, 2)) == BigFloat
        pot_r = Potential([1//2, 0//1, 1//1])
        Akl_r = eigenstate_coeffs(pot_r, 1, 4)
        @test eltype(Akl_r) == Rational{BigInt}
        # Exact agreement with the recursive path under rational arithmetic.
        for l in 0:4, k in 0:size(Akl_r, 1) - 1
            @test Akl_r[k+1, l+1] == A_kl(pot_r, 1, k, l)
        end

        # Sextic: first physical correction sits at BW recursion order l = 4.
        pot6 = Potential([0.5, 0.0, 0.0, 0.0, 1.0])
        Akl6 = eigenstate_coeffs(pot6, 0, 4)
        for l in 0:4, k in 0:size(Akl6, 1) - 1
            @test Akl6[k+1, l+1] ≈ A_kl(pot6, 0, k, l)
        end
    end

    @testset "fill_Akl! buffers are reusable" begin
        # Issue #4: reusing buffers from ν = 2 for ν = 0 left stale entries
        # that the recurrence read as zeros.
        Akl, ε_arr = initialize_Akl_eps(pot, 2, 6)
        fill_Akl!(Akl, ε_arr, pot, 2, 6)
        fill_Akl!(Akl, ε_arr, pot, 0, 6)
        Akl0, ε0 = initialize_Akl_eps(pot, 2, 6)
        fill_Akl!(Akl0, ε0, pot, 0, 6)
        @test ε_arr == ε0
        @test Akl == Akl0
        @test ε_arr[3] == 0.75

        # Larger buffer reused across a change of potential and order: the
        # computed region matches a fresh run, everything else is zero.
        pot_big = Potential([0.5, 1.0, 1.0])
        Akl, ε_arr = initialize_Akl_eps(pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot_big, 3, 6)
        fill_Akl!(Akl, ε_arr, pot, 1, 4)
        Akl1, ε1 = initialize_Akl_eps(pot, 1, 4)
        fill_Akl!(Akl1, ε1, pot, 1, 4)
        rows, cols = size(Akl1)
        @test Akl[1:rows, 1:cols] == Akl1
        @test ε_arr[1:cols] == ε1
        @test all(iszero, Akl[rows+1:end, :])
        @test all(iszero, Akl[:, cols+1:end])
        @test all(iszero, ε_arr[cols+1:end])

        # Invalid inputs throw before any write.
        Akl, ε_arr = initialize_Akl_eps(pot, 1, 4)
        Akl .= 7.0
        ε_arr .= 7.0
        Akl_copy, ε_copy = copy(Akl), copy(ε_arr)
        rows, cols = size(Akl)
        @test_throws DimensionMismatch fill_Akl!(Akl[1:rows-1, :], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl[:, 1:cols-1], ε_arr, pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl, ε_arr[1:cols-1], pot, 1, 4)
        @test_throws DimensionMismatch fill_Akl!(Akl, ε_arr, pot, 2, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, -1, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, pot, 1, -2)
        @test Akl == Akl_copy
        @test ε_arr == ε_copy
        @test_throws ArgumentError initialize_Akl_eps(pot, -1, 4)
    end

    @testset "fill_Akl! rejects unsupported buffers" begin
        # Issue #19: overlapping storage corrupts the recurrence, and buffers of
        # another element type silently drop exactness.
        Akl, ε_arr = initialize_Akl_eps(pot, 0, 4)
        Akl .= 7.0
        ε_arr .= 7.0
        Akl_copy, ε_copy = copy(Akl), copy(ε_arr)
        @test_throws ArgumentError fill_Akl!(Akl, view(Akl, 1, :), pot, 0, 4)
        @test_throws ArgumentError fill_Akl!(Akl, Float32.(ε_arr), pot, 0, 4)
        @test_throws ArgumentError fill_Akl!(Float32.(Akl), ε_arr, pot, 0, 4)
        @test_throws ArgumentError fill_Akl!(Akl, ε_arr, Potential([1//2, 0//1, 1//1]), 0, 4)
        @test Akl == Akl_copy
        @test ε_arr == ε_copy
        # Issue #44: a 3-D buffer passed the size checks and was zeroed before failing.
        A3 = fill(7.0, size(Akl)..., 2)
        @test_throws MethodError fill_Akl!(A3, ε_arr, pot, 0, 4)
        @test all(==(7.0), A3)
        @test ε_arr == ε_copy
    end

    @testset "Iterative path with Rational coefficients (exact)" begin
        # All prior iterative-path tests use Float64. Cover the iterative path
        # under exact Rational{BigInt} arithmetic: results must be type-stable
        # (no Float64 contamination) and exactly equal — not just ≈ — to the
        # recursive path.
        pot_r = Potential([1//2, 0//1, 1//1])
        maxorder = 6
        for ν in 0:3
            Akl, ε_arr = initialize_Akl_eps(pot_r, ν, maxorder)
            @test eltype(Akl) == Rational{BigInt}
            @test eltype(ε_arr) == Rational{BigInt}
            fill_Akl!(Akl, ε_arr, pot_r, ν, maxorder)
            for l in 0:maxorder
                @test ε_arr[l+1] == ε_l(pot_r, ν, l)
            end
        end
    end

    @testset "Irrational rational ω is rejected with ArgumentError" begin
        # 2·(1//3) = 2//3 is not a perfect rational square, so ω would be
        # irrational. Must surface as ArgumentError, consistent with every
        # other construction-time validation failure.
        @test_throws ArgumentError Potential([1//3, 0//1, 1//1])
        # 2·(1//4) = 1//2: square numerator, nonsquare denominator.
        @test_throws ArgumentError Potential([1//4, 0//1, 1//1])
    end

    @testset "find_epoly returns an all-zero vector at odd order" begin
        # Odd-order corrections vanish identically; find_epoly short-circuits
        # to zeros sized to match the next-lower even order (order ÷ 2 + 2).
        e3 = find_epoly(pot, 3)
        @test length(e3) == 3            # == length(find_epoly(pot, 2))
        @test all(iszero, e3)
        @test eltype(e3) == Float64
        # Exact arithmetic: odd order returns exact rational zeros.
        pot_r = Potential([1//2, 0//1, 1//1])
        e5 = find_epoly(pot_r, 5)
        @test length(e5) == 4            # 5 ÷ 2 + 2
        @test all(iszero, e5)
        @test eltype(e5) == Rational{BigInt}
    end

    @testset "find_epoly(order, pot) is deprecated" begin
        @test (@test_deprecated find_epoly(2, pot)) == find_epoly(pot, 2)
    end

    @testset "epoly_taylor_derivatives BigInt-factorial branch (k ≥ 20)" begin
        # Exercise the k ≥ 20 path (factorial(big(k))) without an expensive
        # high-order find_epoly: a synthetic length-22 epoly makes k run 1:21.
        # All-ones rational coefficients let us pin the exact factorial values.
        epoly_big = [big(1)//1 for _ in 1:22]
        ds = epoly_taylor_derivatives(epoly_big)
        @test length(ds) == 21
        @test ds[19] == factorial(19)        # last Int-factorial step  (k < 20)
        @test ds[20] == factorial(big(20))   # first BigInt step        (k ≥ 20)
        @test ds[21] == factorial(big(21))   # overflows Int64 — exact via BigInt
    end

    @testset "fill_Akl! skips only vanishing cells" begin
        # One potential per order step d: harmonic (0), cubic+quartic (1),
        # quartic (2), quintic (3), sextic (4), sextic+octic (2 from {4, 6}).
        # Buffers are pre-filled with junk, so skipped cells must be reset to
        # zero; the recursive A_kl/ε_l path serves as the oracle.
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
        end
    end

    @testset "Aqua quality assurance" begin
        # Standard Julia package-hygiene checks: method ambiguities, undefined
        # exports, unbound type parameters, stale/undeclared deps, missing
        # compat bounds, type piracy. Expected to pass cleanly (zero runtime
        # deps, strictly-more-specific Potential constructors).
        Aqua.test_all(BenderWu)
    end

    # Nested testsets share this scope: assigning `pot` inside one rebinds the fixture.
    @test pot.vcoeffs == [0.5, 0.0, 1.0] && eltype(pot.vcoeffs) == Float64

end
