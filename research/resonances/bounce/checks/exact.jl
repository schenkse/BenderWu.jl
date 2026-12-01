# Exact-arithmetic checks of BounceBW.jl (no floating point except the periods).
#
#   julia --project=research/resonances research/resonances/bounce/checks/exact.jl
using Test, BenderWu

include("../BounceBW.jl")
include("../../widths/WidthReconstruction.jl")
include("cases.jl")
using .BounceBW
const B = BounceBW
const Rat = Rational{BigInt}

setprecision(BigFloat, 512)

@testset "Dunham residue at the minimum reproduces the package energies" begin
    for c in CASES, ν in 0:3
        _, _, E = riccati(c.pot, ν, 7)
        @test E == [ε_l(c.pot, ν, 2m) for m in 0:6]
    end
    # ω ≠ 1
    p = Potential([2//1, -1//1, 1//3])
    @test riccati(p, 1, 5)[3] == [ε_l(p, 1, 2m) for m in 0:4]
end

# For ν = 0, log ψ_BW + ωx²/2 = Σ_{l,k} c_{l,k} g^l x^k and the WKB primitive
# Φ_n(q) = ∫₀^q σ_n collects the diagonal l - k = 2n - 2:  c_{l,k} = -[q^k] Φ_n.
@testset "σ_n are the diagonals of the package's BW wavefunction" begin
    for c in CASES
        lmax, nmax = 10, 6
        A = eigenstate_coeffs(c.pot, 0, lmax)
        Z = B.Lau[B.lau(A[:, l+1]) for l in 1:lmax]             # P_l(x), P_0 = 1
        L = B.series_log(Z, typemax(Int) ÷ 2)
        ctx, σ, _ = riccati(c.pot, 0, nmax)
        Φ(n, k) = (s = σ[n+1];
                   (B.sercoef(ctx, s.A, -s.b // 1, k - 1) + B.sercoef(ctx, s.B, 1 // 2 - s.b, k - 1)) / k)
        ok = true
        for l in 1:lmax, k in 1:B.maxdeg(L[l])
            n2 = l - k + 2                                      # 2n
            expected = (isodd(n2) || n2 < 0 || n2 > 2nmax) ? nothing : -Φ(n2 ÷ 2, k)
            n2 > 2nmax && continue
            ok &= B.coef(L[l], k) == something(expected, zero(Rat))
        end
        @test ok
        # no constant terms and no poles for ν = 0
        @test all(iszero(B.coef(x, 0)) for x in L)
        @test all(iszero(B.sercoef(ctx, s.A, -s.b // 1, k) + B.sercoef(ctx, s.B, 1 // 2 - s.b, k))
                  for s in σ[2:end], k in -12:-1)
    end
end

@testset "published and independently reconstructed coefficients" begin
    quartic = Potential([1//2, 0//1, -1//1])
    for ν in 0:3
        d = decay_series(quartic, ν, 8)
        @test d.exits[1].f == WidthReconstruction.quartic_fluctuations(8; ν).f   # Dunne–Ünsal route
        @test d.exits[1].f[2] == -(102ν^2 + 174ν + 95) // 24
        @test length(d.exits) == 2 && d.exits[1].f == d.exits[2].f
    end
    # Jentschura, Surzhykov, Zinn-Justin (2010), arXiv:1001.3910, Eqs. (4.13) and (4.15), g = -ħ
    @test decay_series(quartic, 0, 6).exits[1].f ==
          Rat[1, -95//24, -13259//1152, -8956043//82944, -11481557783//7962624,
              -4580883830443//191102976, -12914334973382407//27518828544]
    @test decay_series(quartic, 1, 3).exits[1].f == Rat[1, -371//24, -3371//1152, -33467903//82944]
    # same paper, cubic, Eqs. (4.5) and (4.7)
    cubic = decay_series(Potential([1//2, -1//1]), 0, 7)
    @test cubic.exits[1].f == Rat[1, -169//16, -44507//512, -86071851//40960, -189244716209//2621440,
                                  -128830328039451//41943040, -1027625748709963623//6710886400,
                                  -933142404651555165943//107374182400]
    @test cubic.exits[1].I[1] == (1//15, Rat[0])                # S = 2/15 exactly
    @test decay_series(Potential([1//2, -1//1]), 1, 4).exits[1].f ==
          Rat[1, -853//16, 33349//512, -395368511//40960, -1788829864593//2621440]
    # Çavuşoğlu, Kozçaz, Tezgin (2024), arXiv:2311.17850, Eqs. (42) and (45):
    # false vacuum of V = x²/2 - γx³ + x⁴/2 at γ = 21/20
    ckt = decay_series(Potential([1//2, -21//20, 1//2]), 0, 3).exits[1]
    @test ckt.f == Rat[1, -9020267//787200, -15551376740243//1239367680000,
                       -6676028154247025473771//14634453565440000000]
    @test abs(ckt.S - (20920 - 2583 * log(big(41))) / 48000) < big(10.0)^-80
    @test abs(ckt.K - 2 / sqrt(big(π) * (big(21 // 20)^2 - 1))) < big(10.0)^-80
end

# Γ(z) in BigFloat: shift the argument up by 60 and use Stirling's series.
function biggamma(z)
    w = z + 60
    lg = (w - 1 // 2) * log(w) - w + log(2 * big(π)) / 2
    for (k, b) in enumerate((1 // 6, -1 // 30, 1 // 42, -1 // 30, 5 // 66, -691 // 2730, 7 // 6, -3617 // 510))
        lg += b / (2k * (2k - 1) * w^(2k - 1))
    end
    return exp(lg) / prod(z + i for i in 0:59)
end

# A case with genuine periods: V = q²/2 - q⁵, compared with JSZJ (2010), Eqs. (4.20)
# and (4.22), g_JSZJ^(1/3) = ħ. The action and the ħ¹ term follow their instanton
# function A₅; the ħ² and ħ³ terms are the printed width coefficients.
@testset "quintic monomial against published Γ(1/3) coefficients" begin
    e = decay_series(Potential([2 => 1//2, 5 => -1//1]), 0, 3; nodes=200).exits[1]
    @test [x[1] for x in e.I] == Rat[0, 0, 0, 0, 98051//5760]
    @test [x[2] for x in e.I] == [Rat[0, 0, 3//7], Rat[-1//2, 0, 0], Rat[0, -3//8, 0], Rat[0, 0, 275//108], Rat[0, 0, 0]]
    G1, G2, c = biggamma(big(1) / 3), biggamma(big(2) / 3), cbrt(big(2))
    tol = big(10.0)^-30
    @test abs(e.S - 3sqrt(big(3)) * G2^3 / (7big(π) * c)) < tol
    @test abs(e.K - c / sqrt(big(π))) < tol
    @test abs(e.f[2] - sqrt(big(3)) * G1^3 / (c^2 * 8big(π))) < tol
    @test abs(e.f[3] - (3G1^6 / (c * 256big(π)^2) - 275G2^3 / (c * 36sqrt(big(3)) * big(π)))) < tol
    @test abs(e.f[4] - (-big(111353) / 1152 - 275big(π) / (216sqrt(big(3))) + sqrt(big(3)) * G1^9 / (4096big(π)^3))) < tol
end

@testset "structure of the reduction" begin
    for c in CASES
        d = decay_series(c.pot, 0, 5)
        @test length(d.exits) == c.exits
        @test (eltype(d.exits[1].f) == Rat) == c.rational
        # both exits of a quartic share every fluctuation coefficient
        c.name == "asymmetric quartic" && @test d.exits[1].f == d.exits[2].f
    end
end

@testset "closed forms for the periods of cubic and quartic potentials" begin
    # M₋₁ = log(4ω² q_e / (2ω² + u₁ q_e)) / ω,   U = ω² + u₁ q + u₂ q²
    for c in CASES
        B.maxdeg(B.Ctx(c.pot).U) ≤ 2 || continue
        for e in decay_series(c.pot, 0, 1).exits
            p = e.side == :right ? c.pot : reflect(c.pot)
            u1 = length(p.vcoeffs) ≥ 2 ? 2p.vcoeffs[2] : 0
            @test abs(e.M[1] - log(4e.qe / (2 + u1 * e.qe))) < big(10.0)^-80
        end
    end
    # tilted double well U = (1-q)(1-q/3):  M₀ = √3 log(2+√3),  S = 2 - (2/3) M₀
    e = decay_series(Potential([1//2, -2//3, 1//6]), 0, 1).exits[1]
    @test e.I[1] == (1, Rat[0, -1//3])
    @test abs(e.M[2] - sqrt(big(3)) * log(2 + sqrt(big(3)))) < big(10.0)^-80
    @test abs(e.S - (2 - 2 / sqrt(big(3)) * log(2 + sqrt(big(3))))) < big(10.0)^-80
end

# x → x/√ω maps ½ω²x² + g v₃ x³ onto ω·(½y² + g v₃ ω^(-5/2) y³), so for ω = 2:
# S → 32 S, K → 2^(7/2) K, f_m → f_m / 32^m relative to ω = 1.
@testset "covariance under rescaling of ω" begin
    for ν in 0:2
        a = decay_series(Potential([2//1, -1//1]), ν, 5).exits[1]
        b = decay_series(Potential([1//2, -1//1]), ν, 5).exits[1]
        @test a.I[1][1] == 32 * b.I[1][1]
        @test abs(a.K / b.K - sqrt(big(2))^(7 + 10ν)) < big(10.0)^-80
        @test a.f == [b.f[m+1] / big(32)^m for m in 0:5]
    end
end

println("\nExact fluctuation coefficients f_m (Γ ∝ Σ f_m g^(2m)), ground state")
for c in CASES
    t = @elapsed d = decay_series(c.pot, 0, 6)
    println("\n", c.name, ":  V = ", c.formula, "   (", round(t; digits=2), " s)")
    for e in d.exits
        println("  ", e.side, " exit q_e = ", round(Float64(e.qe); digits=6),
                ",  S = ", round(Float64(e.S); digits=12), ",  K = ", round(Float64(e.K); digits=12))
        println("    S/2 = ", e.I[1][1], " + ", e.I[1][2], " · periods")
        if eltype(e.f) == Rat
            println("    f = ", join(string.(e.f), ", "))
        else
            for n in 2:4
                println("    I_", n, " = ", e.I[n+1][1], " + ", e.I[n+1][2], " · [M₋₁, M₀, …]")
            end
            println("    periods = ", round.(Float64.(e.M); digits=12))
            println("    f ≈ ", join(string.(round.(Float64.(e.f); sigdigits=12)), ", "))
        end
    end
end

println("\nLevel dependence, cubic V = q²/2 - q³:  f_1(ν), f_2(ν)")
for ν in 0:4
    f = decay_series(Potential([1//2, -1//1]), ν, 2).exits[1].f
    println("  ν = ", ν, ":  ", f[2], ",  ", f[3])
end
println("Level dependence, tilted double well:  f_1(ν), f_2(ν)")
for ν in 0:4
    f = decay_series(Potential([1//2, -2//3, 1//6]), ν, 2).exits[1].f
    println("  ν = ", ν, ":  ", f[2], ",  ", f[3])
end
