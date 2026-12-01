# Resurgence check: the exact width series predicts the large-order behaviour
# of the package's BW coefficients, and conversely the coefficients alone
# return the bounce action, the prefactor and the first fluctuation term.
#
#   ε_{2m} ≃ -(1/2π) Σ_exits K Σ_j f_j Γ(m+ν+½-j) / S^(m+ν+½-j)
#
#   julia --project=research/resonances research/resonances/bounce/checks/large_order.jl
using Printf, Test, BenderWu

include("../BounceBW.jl")
include("cases.jl")
using .BounceBW

setprecision(BigFloat, 1024)
const MMAX = 130
const J = 8

"BW coefficients E_m = ε_{2m}, m = 0:mmax, in BigFloat."
function bw_coeffs(pot, ν, mmax)
    p = Potential(BigFloat.(pot.vcoeffs))
    A, ε = initialize_Akl_eps(p, ν, 2mmax)
    fill_Akl!(A, ε, p, ν, 2mmax)
    return ε[1:2:end]
end

"Richardson extrapolation of order N of a sequence a(m) = a∞ + c₁/m + c₂/m² + …"
richardson(a, m, N) =
    sum((-1)^(k + N) * big(m + k)^N * a(m + k) / (factorial(big(k)) * factorial(big(N - k))) for k in 0:N)

names = ("cubic", "inverted quartic", "asymmetric quartic",
         "tilted double well (false vacuum)", "quintic (false vacuum right, escape left)")

@testset "large-order behaviour of BW coefficients" begin
    for c in CASES, ν in (c.name in ("cubic", "tilted double well (false vacuum)") ? (0, 1) : (0,))
        c.name in names || continue
        t = @elapsed E = bw_coeffs(c.pot, ν, MMAX)
        # floating-point BW recursion against the exact one
        exact = ε_l(c.pot, ν, 60)
        @test abs(E[31] / exact - 1) < big(10.0)^-200
        d = decay_series(c.pot, ν, J)
        @printf("\n%s, ν = %d   V = %s   (%d coefficients in %.0f s)\n", c.name, ν, c.formula, MMAX, t)
        println("  relative deviation ε_2m / prediction - 1, prediction truncated after f_j")
        @printf("  %-5s", "m")
        foreach(j -> @printf(" %-10s", "j=$j"), (0, 1, 2, 4, 6, 8))
        println()
        dev(m, j) = Float64(E[m+1] / large_order(d, m; order=j) - 1)
        for m in (30, 60, 120)
            @printf("  %-5d", m)
            foreach(j -> @printf(" %-10.2e", dev(m, j)), (0, 1, 2, 4, 6, 8))
            println()
        end
        @test abs(dev(120, 8)) < 1e-9
        @test abs(dev(120, 8)) < abs(dev(120, 4)) < abs(dev(120, 1)) < abs(dev(120, 0))

        # Reverse direction: action, prefactor and f_1 from the coefficients alone
        # (the power b = ν + ½ is assumed; N = 12 Richardson steps at m = 100).
        e = d.exits[argmin([x.S for x in d.exits])]
        nexits = count(x -> abs(x.S - e.S) < 1e-30, d.exits)
        b = ν + 1 // 2
        S_est = richardson(m -> (m + b - 1) * E[m] / E[m+1], 100, 12)
        norm(m) = -2BigFloat(π) * E[m+1] * e.S^(m + b) / BounceBW.gamma_half(m + ν)
        K_est = richardson(norm, 100, 12) / nexits
        f1_est = richardson(m -> (norm(m) / (nexits * e.K) - 1) * (m + b - 1) / e.S, 100, 12)
        @printf("  from coefficients alone:  S = %.20f   (exact %.20f)\n", S_est, e.S)
        @printf("                            K = %.20f   (exact %.20f)\n", K_est, e.K)
        @printf("                          f_1 = %.14f   (exact %.14f)\n", f1_est, e.f[2])
        @test abs(S_est / e.S - 1) < 1e-9
        @test abs(K_est / e.K - 1) < 1e-8
    end
end

# Even sextic: U = 1 - 2q⁴ has two real and two imaginary zeros with |S| equal.
# The imaginary exits contribute (-1)^m times the real ones, so odd orders
# vanish and even orders double. This also discriminates the value of f_6.
@testset "even sextic: real and imaginary exits" begin
    c = only(x for x in CASES if x.name == "inverted sextic")
    E = bw_coeffs(c.pot, 0, 140)
    @test all(iszero, E[2:2:end])
    d = decay_series(c.pot, 0, 8)
    println("\n", c.name, "   V = ", c.formula, "   ε_2m / (2 × prediction) - 1")
    dev(m, j) = Float64(E[m+1] / (2 * large_order(d, m; order=j)) - 1)
    for m in (40, 80, 140)
        @printf("  m = %-4d", m)
        foreach(j -> @printf(" j=%d: %-10.2e", j, dev(m, j)), (0, 2, 4, 6, 8))
        println()
    end
    @test abs(dev(140, 8)) < 1e-13
    @test abs(dev(140, 8)) < abs(dev(140, 6)) < abs(dev(140, 4)) < abs(dev(140, 2))
    @test d.exits[1].f[7] == -287688525 // 8192
end
