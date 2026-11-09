# Termination / Casoratian roots (Resonances.jl) versus the independent
# complex-scaling Hermite-basis solver (reference_complex_scaling.jl).
# Quartic V = x²/2 - g x⁴ (ν = 0, 1, 2) and cubic V = x²/2 - g x³ (ν = 0, 1).
# Roots of the recursion conditions are tracked in g from small coupling, so no
# information from the reference enters them. The cubic Casoratian needs extra
# working precision (it resolves the weaker of two growing components; see
# report §4.3), hence 768 bits there. Complex scaling: M = 400, 384 bits.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
module CS
include(joinpath(@__DIR__, "..", "reference_complex_scaling.jl"))
end
using .Resonances, BenderWu, Printf

digits(a, b) = iszero(a - b) ? 99 : max(0, floor(Int, -log10(abs(a - b) / abs(b))))
fmt(x) = @sprintf("% .36e", x)

const PREC_CS = 384
systems = (
    (sys = :quartic, gs = [1//200 * i for i in 2:20], νs = 0:2, keep = (1//10, 1//20, 1//50, 1//100),
     pot = g -> Potential([1//2, 0//1, -g]), method = :termination, α = -1//4, θ = π / 6, prec = 384),
    (sys = :cubic, gs = [1//100 * i for i in 3:10], νs = 0:1, keep = (1//10, 7//100, 1//20),
     pot = g -> Potential([1//2, -g]), method = :casoratian, α = -1//5, θ = π / 10, prec = 768),
)

println("system   g      ν  Re E (recursion)                            Im E (recursion)                            digits Re/Im vs CS   t_rec[s]  t_CS[s]")
for s in systems, ν in s.νs
    t_rec = @elapsed roots = setprecision(s.prec) do
        track(s.pot, s.gs, ν; N = 1600, β = cis(s.α * big(π)), method = s.method)
    end
    for (g, E) in zip(s.gs, roots)
        g in s.keep || continue
        t_cs = @elapsed ref = CS.resonance(s.sys, g, ν; θ = s.θ, M = 400, prec = PREC_CS).E
        @printf("%-8s %-6s %d  %s  %s   %3d / %3d          %6.2f   %6.2f\n", s.sys, g, ν,
                fmt(real(E)), fmt(imag(E)), digits(real(E), real(ref)), digits(imag(E), imag(ref)),
                t_rec / length(s.gs), t_cs)
    end
end
