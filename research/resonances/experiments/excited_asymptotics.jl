# Small-g check of excited-state widths of V = x²/2 - g x⁴ against the bounce
# formula (validation only, derived in report §7.2):
#   Im E_n ≈ -√(2/(πg)) (4/g)^n e^{-1/(3g)} / n!.
# Prints R = -Im E_n / formula and (R - 1)/g, whose limit is the first
# fluctuation coefficient. Precision ≈ 2.2/g bits resolves Im E with margin.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

asym(g, n) = sqrt(2 / (big(π) * g)) * (4 / g)^n / factorial(n) * exp(-1 / (3g))

println("  g        ν   Re E_ν            R(g)        (R-1)/g     -(102ν²+174ν+95)/24")
for g in (1//200, 1//1000, 1//4000), ν in 0:2
    setprecision(round(Int, 2.2 / g) + 300) do
        pot = Potential([1//2, 0//1, -g])
        N = round(Int, 3 / g) + 400
        E = newton(E -> termination(pot, E; N, β = cis(-big(π) / 4), parity = iseven(ν) ? :even : :odd),
                   bw_seed(pot, ν); maxiter = 300)[1]
        r = -imag(E) / asym(big(g), ν)
        @printf("  %-7s  %d   %.12f   %.8f   %8.3f    %8.3f\n", g, ν, real(E), r, (r - 1) / g,
                -(102ν^2 + 174ν + 95) / 24)
    end
end
