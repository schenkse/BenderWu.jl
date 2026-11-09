# Same code, other potentials: the admissible phase window of β and an
# independent boundary condition for potentials not covered by the reference.
#  (1) Cubic V = x²/2 - g x³ (Casoratian): predicted window α ∈ (-2π/5, 0).
#  (2) Inverted sextic V = x²/2 - g x⁶ (termination, even states): predicted
#      window α ∈ (-π/2, 0); cross-checked with a Dirichlet condition on the ray
#      arg x = π/8 beyond the barrier, and (validation only) with the one-bounce
#      formula Im E₀ ≈ -√(2/π) (2g)^{-1/4} exp(-π/(4√(2g))).
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

function window_scan(pot, f, αdegs, Eref)
    E0 = bw_seed(pot, 0)
    for αdeg in αdegs
        β = cis(big(αdeg) * big(π) / 180)
        E1, E2 = (newton(E -> f(E, N, β), E0; maxiter = 300)[1] for N in (800, 1600))
        d = abs(E2 - E1)
        lim = d > 1e-8 ? "none" : abs(E2 - Eref) < 1e-8 ? "E*" :
              abs(E2 - conj(Eref)) < 1e-8 ? "conj(E*)" :
              abs(E2 + conj(Eref)) < 1e-8 ? "-conj(E*)" : "other"
        @printf("    α = %5d°   E(1600) = % .12f %+.6ei   |E1600-E800| = %.1e   %s\n",
                αdeg, real(E2), imag(E2), d, lim)
    end
end

setprecision(1024) do
    println("(1) Cubic g = 0.1, Casoratian; predicted window α ∈ (-72°, 0°)")
    pot = Potential([1//2, -1//10])
    f = (E, N, β) -> casoratian(pot, E; N, β)
    Eref = newton(E -> f(E, 1600, cis(-big(π) / 5)), bw_seed(pot, 0))[1]
    window_scan(pot, f, (-90, -80, -70, -60, -36, -15, -5, 5, 20), Eref)

    println("\n(2) Inverted sextic V = x²/2 - g x⁶, termination with β = e^{-iπ/4}")
    asym(g) = sqrt(2 / big(π)) * (2g)^(-1//4) * exp(-big(π) / (4 * sqrt(2 * big(g))))
    println("    g         Re E                  Im E                 |E1600-E800|  |E_Dir-E|  -Im E/bounce")
    for g in (1//100, 1//300, 1//1000, 1//3000)
        pot = Potential([1//2, 0//1, 0//1, 0//1, -g])
        E0 = bw_seed(pot, 0; maxorder = 40)
        β = cis(-big(π) / 4)
        E1, E2 = (newton(E -> termination(pot, E; N, β), E0; maxiter = 300)[1] for N in (800, 1600))
        x = 2.5 / sqrt(sqrt(2 * big(g))) * cis(big(π) / 8)   # 2.5 × outer turning point
        Ed = newton(E -> dirichlet(pot, E; points = (x,), N = 3000, β, parity = :even), E2; maxiter = 300)[1]
        @printf("    %-7s  %.18f  %.12e   %.1e      %.1e    %.6f\n", g, real(E2), imag(E2),
                abs(E2 - E1), abs(Ed - E2), -imag(E2) / asym(g))
    end
    println("\n    window scan, g = 1/300; predicted α ∈ (-90°, 0°)")
    pot = Potential([1//2, 0//1, 0//1, 0//1, -1//300])
    f = (E, N, β) -> termination(pot, E; N, β)
    Eref = newton(E -> f(E, 1600, cis(-big(π) / 4)), bw_seed(pot, 0; maxorder = 40))[1]
    window_scan(pot, f, (-120, -100, -90, -80, -45, -10, 10), Eref)
end
