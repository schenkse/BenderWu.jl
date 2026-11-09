# Where do the roots of the termination condition a_N(E) = 0 go as the phase of
# the Gaussian parameter β = e^{iα} varies? Inverted quartic V = x²/2 - g x⁴,
# g = 0.1, ground state, N = 400 and 800, 400-bit precision.
#
# Prediction (report §3): α ∈ (-2π/3, 0) → resonance E*, α ∈ (0, 2π/3) → its
# conjugate, |α| > 2π/3 → -E_AHO (minus the bound state of x²/2 + g x⁴),
# no convergence on the sector boundaries α = 0, ±2π/3.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

setprecision(400) do
    g = 1//10
    pot = Potential([1//2, 0//1, -g])
    E0 = bw_seed(pot, 0)
    aho = newton(E -> termination(Potential([1//2, 0//1, g]), E; N = 800, β = 1), E0)[1]
    res = newton(E -> termination(pot, E; N = 2000, β = cis(-big(π) / 4)), E0)[1]
    @printf("resonance (N=2000, α=-45°): %.15f %+.15fi\n", real(res), imag(res))
    @printf("bound state of x²/2 + 0.1x⁴ (β=1, N=800): %.15f\n\n", real(aho))
    println("  α[deg]  Re E(N=800)          Im E(N=800)         |E800-E400|  limit")
    for αdeg in -180:15:180
        β = cis(big(αdeg) * big(π) / 180)
        E4, E8 = (newton(E -> termination(pot, E; N, β), E0; maxiter = 300)[1] for N in (400, 800))
        d = abs(E8 - E4)
        lim = d > 1e-6 ? "none" :
              abs(E8 - res) < 1e-6 ? "E*" :
              abs(E8 - conj(res)) < 1e-6 ? "conj(E*)" :
              abs(E8 + aho) < 1e-6 ? "-E_AHO" : "other"
        @printf("  %5d   % .15f  % .15f  %.1e      %s\n", αdeg, real(E8), imag(E8), d, lim)
    end
end
