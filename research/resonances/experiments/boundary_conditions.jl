# Finite-radius boundary conditions on the complex-scaled ray x = R e^{iπ/6} for
# V = x²/2 - g x⁴, and the order of the limits N → ∞, R → ∞.
#  (1) Dirichlet ψ(x_R) = 0 and asymptotic Robin ψ'/ψ = y_out(x_R) with N large
#      enough for the Taylor series to converge at x_R: error vs R compared with
#      the WKB estimate exp(-2 Re S(x_R)), S(x) = [1 - (1 - 2g x²)^{3/2}]/(6g).
#  (2) Fixed N, R → ∞: the Dirichlet root tends to the termination root a_N = 0,
#      so the result depends on the Gaussian parameter β (not on θ).
#  (3) β = 1: real termination roots near E_R scatter on the scale Γ/2.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

const βgood = cis(-big(π) / 4)
reference(pot) = newton(E -> termination(pot, E; N = 3000, β = βgood), bw_seed(pot, 0); maxiter = 300)[1]

function wkb_exponent(g, x)
    z = 1 - 2g * x^2                    # continuous branch from z = 1 along the ray
    return (1 - z * sqrt(z)) / (6g)     # sqrt has its cut on the negative axis; z stays in Im z < 0
end

setprecision(512) do
    println("(1) Dirichlet and Robin on the ray arg x = π/6 (β = 1 series, N ∝ R²+R³)")
    for g in (1//10, 1//50)
        pot = Potential([1//2, 0//1, -g]); Eref = reference(pot)
        @printf("  g = %s, E_ref = %.15f %+.15ei\n", g, real(Eref), imag(Eref))
        println("    R√(2g)  N      Dirichlet |ΔE|  rel ΔIm   e^{-2ReS}   Robin(M) |ΔE|")
        for ρ in (1.0, 1.5, 2.0, 2.5, 3.0)
            R = BigFloat(ρ) / sqrt(2 * BigFloat(g)); x = R * cis(big(π) / 6)
            N = ceil(Int, 6 * Float64(R)^2 + 4 * sqrt(2 * Float64(g)) * Float64(R)^3 + 60)
            Ed = newton(E -> dirichlet(pot, E; points = (x,), N, parity = :even), Eref; maxiter = 300)[1]
            rob = [(M, abs(newton(E -> robin(pot, E; x, N, M), Eref; maxiter = 300)[1] - Eref))
                   for M in (2, 4, 8, 16, 24)]
            M, er = rob[argmin(last.(rob))]
            @printf("    %4.1f  %5d   %.2e      %.1e   %.1e     %.2e (M=%d)\n", ρ, N,
                    abs(Ed - Eref), abs(imag(Ed - Eref) / imag(Eref)),
                    exp(-2real(wkb_exponent(BigFloat(g), x))), er, M)
        end
    end

    println("\n(2) Fixed N = 120, R → ∞ (g = 0.1): Dirichlet root → termination root of the same series")
    g = 1//10; pot = Potential([1//2, 0//1, -g]); Eref = reference(pot)
    for (lbl, β) in (("β = 1", 1), ("β = e^{-iπ/4}", βgood))
        Eh = newton(E -> termination(pot, E; N = 120, β), Eref; maxiter = 300)[1]
        @printf("  %s: a_120 = 0 root %.12f %+.3ei\n", lbl, real(Eh), imag(Eh))
        for ρ in (2.0, 3.0, 6.0, 10.0, 30.0)
            x = BigFloat(ρ) / sqrt(2 * BigFloat(g)) * cis(big(π) / 6)
            E = newton(E -> dirichlet(pot, E; points = (x,), N = 120, β, parity = :even), Eref; maxiter = 300)[1]
            @printf("    R√(2g) = %4.1f   E = %.12f %+.6ei   |E - E*| = %.1e   |E - E_term| = %.1e\n",
                    ρ, real(E), imag(E), abs(E - Eref), abs(E - Eh))
        end
    end

    println("\n(3) β = 1 termination: real root nearest E_R (g = 0.05), offset in units of Γ/2")
    g = 1//20; pot = Potential([1//2, 0//1, -g]); Eref = reference(pot)
    ER, h = real(Eref), -imag(Eref)
    for N in 200:100:1200
        f(E) = real(termination(pot, Complex(E, zero(E)); N, β = 1)[1])
        grid = range(ER - 10h, ER + 10h; length = 2001)
        vals = f.(grid)
        roots = BigFloat[]
        for i in 1:length(grid)-1
            sign(vals[i]) == sign(vals[i+1]) && continue
            lo, hi, flo = grid[i], grid[i+1], vals[i]
            for _ in 1:120
                mid = (lo + hi) / 2; fm = f(mid)
                sign(fm) == sign(flo) ? (lo = mid; flo = fm) : (hi = mid)
            end
            push!(roots, (lo + hi) / 2)
        end
        offs = join((@sprintf("% .3f", (r - ER) / h) for r in roots), ", ")
        @printf("  N = %4d  real roots in E_R ± 10Γ/2 at (E-E_R)/(Γ/2) = %s\n", N, offs)
    end
end
