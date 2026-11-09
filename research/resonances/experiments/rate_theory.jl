# Convergence mechanism of the termination condition (report §3.3). For large N,
#   a_N = (1/2πi) ∮ u(x) x^{-N-1} dx,  u = e^{b x²/2} ψ,
# is a sum of saddle-point contributions, one per Stokes direction φ_j where a
# WKB exponential of ψ is maximally dominant:
#   u_j ~ C_j x^{-1} exp(b x²/2 + σ_j i(c x³ - κ x)),  c = √(2g)/3, κ = 1/(2√(2g)),
# σ = -1 (incoming) at φ = π/6, σ = +1 (outgoing) at φ = -π/6, π/2. The root
# error should scale like the largest competitor/dominant ratio
#   exp(Re F_j(x_j) - Re F_dom(x_dom)) · |F''_dom/F''_j|^{1/2},
#   F(x) = b x²/2 + σ i(c x³ - κ x) - (N+2) log x,
# up to an N-independent constant. We print observed and predicted log10 errors.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

# Saddle x_* of F near direction φ and the log-magnitude of its contribution.
function saddle_logmag(b, σ, c, κ, N, φ)
    x = (big(N) / (3c))^(1 // 3) * cis(big(φ))
    P(x)  = b * x^2 + σ * im * (3c * x^3 - κ * x) - (N + 2)      # x F'(x)
    dP(x) = 2b * x + σ * im * (9c * x^2 - κ)
    for _ in 1:60
        x -= P(x) / dP(x)
    end
    F   = b * x^2 / 2 + σ * im * (c * x^3 - κ * x) - (N + 2) * log(x)
    Fpp = b + σ * im * 6c * x + (N + 2) / x^2
    return real(F) - log(abs(Fpp)) / 2
end

setprecision(512) do
    for g in (1//10, 1//20), αfrac in (-1//3, -1//4)
        pot = Potential([1//2, 0//1, -g])
        b = cis(αfrac * big(π))
        Eref = newton(E -> termination(pot, E; N = 4000, β = b), bw_seed(pot, 0); maxiter = 300)[1]
        c, κ = sqrt(2 * big(g)) / 3, 1 / (2 * sqrt(2 * big(g)))
        println("g = $g, α = $(αfrac)π")
        println("     N    log10|E_N-E|   log10 predicted ratio   difference")
        for N in (100, 200, 400, 800, 1600)
            E = newton(E -> termination(pot, E; N, β = b), Eref; maxiter = 300)[1]
            dom = saddle_logmag(b, -1, c, κ, N, π / 6)
            comp = max(saddle_logmag(b, 1, c, κ, N, -π / 6), saddle_logmag(b, 1, c, κ, N, π / 2))
            obs, pred = log10(abs(E - Eref)), (comp - dom) / log(big(10))
            @printf("  %5d   %8.2f        %8.2f              %6.2f\n", N, obs, pred, obs - pred)
        end
    end
end
