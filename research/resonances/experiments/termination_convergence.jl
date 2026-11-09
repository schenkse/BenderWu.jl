# Convergence of the termination condition a_N(E) = 0 with β = e^{-iπ/4} for the
# ground-state resonance of V = x²/2 - g x⁴: dependence on N, precision, and g.
# Reference value per g: largest N at twice the precision.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

const β = cis(-big(π) / 4)
asym(g) = sqrt(2 / (big(π) * g)) * exp(-1 / (3 * big(g)))   # validation only

solve(pot, N, E0) = newton(E -> termination(pot, E; N, β), E0; maxiter = 300)

cases = [  # (g, precision bits, N list)
    (1//10,   256,  [20, 40, 80, 160, 320, 640, 1280]),
    (1//20,   256,  [20, 40, 80, 160, 320, 640, 1280]),
    (1//50,   256,  [20, 40, 80, 160, 320, 640, 1280]),
    (1//100,  320,  [40, 80, 160, 320, 640, 1280]),
    (1//200,  400,  [80, 160, 240, 320, 640, 1280]),
    (1//500,  800,  [160, 320, 480, 640, 960, 1280, 2560]),
    (1//1000, 1200, [320, 640, 960, 1280, 1920, 2560]),
]

summary = []
for (g, prec, Ns) in cases
    pot = Potential([1//2, 0//1, -g])
    Eref = setprecision(2prec) do
        solve(pot, 2Ns[end], bw_seed(pot, 0))[1]
    end
    println("g = $g   precision $prec bits   reference: N = $(2Ns[end]) at $(2prec) bits")
    println("    N    |E_N - E_ref|   |ΔIm E|/|Im E|   Newton its   time[s]")
    setprecision(prec) do
        E0 = bw_seed(pot, 0)
        for N in Ns
            t = @elapsed (E, ok, it) = solve(pot, N, E0)
            @printf("  %5d   %.2e        %.2e         %3d %s       %.3f\n", N,
                    abs(E - Eref), abs(imag(E - Eref)) / abs(imag(Eref)), it, ok ? " " : "!", t)
        end
    end
    r = -imag(Eref) / asym(g)
    push!(summary, (g, Eref, r))
    @printf("  Re E = % .40e\n  Im E = % .40e\n", real(Eref), imag(Eref))
    @printf("  -Im E / (sqrt(2/(πg)) e^{-1/(3g)}) = %.12f\n\n", r)
end

println("Small-g ratio R(g) = -Im E_0 / leading asymptotic (validation only)")
println("   g        R(g)              (R-1)/g")
for (g, _, r) in summary
    @printf("  %-7s  %.12f   %.6f\n", g, r, (r - 1) / g)
end
# Polynomial fits R = 1 + c1 g + c2 g² + ... through the smallest couplings.
# Literature (Jentschura, Surzhykov, Zinn-Justin, Ann. Phys. 325, 1135 (2010),
# Eq. (4.13), converted to this sign convention): c1 = -95/24, c2 = -13259/1152.
small = sort(summary; by = first)[1:4]
y = [r - 1 for (_, _, r) in small]
c3 = [BigFloat(g)^j for (g, _, _) in small[1:3], j in 1:3] \ y[1:3]
c4 = [BigFloat(g)^j for (g, _, _) in small, j in 1:4] \ y
@printf("fit through 3 points: c1 = %.6f  c2 = %.3f\n", c3[1], c3[2])
@printf("fit through 4 points: c1 = %.6f  c2 = %.3f\n", c4[1], c4[2])
@printf("literature:           c1 = %.6f  c2 = %.3f\n", -95/24, -13259/1152)
