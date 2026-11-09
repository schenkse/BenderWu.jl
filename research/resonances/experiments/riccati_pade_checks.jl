# Riccati–Padé (riccati_pade.jl) against the termination condition, ground state of
# V = x²/2 - g x⁴, quantization condition H_D^0(E) = 0.
#  (A) g = 1/20: continuation in unit steps of D (Newton at D+1 from the root at D) up to
#      D = 60. Larger steps fail: near the resonance H_D has a tight cluster of roots.
#  (B) g = 1/200, |Im E| ≈ 1.2e-28. H_D is a real polynomial in E, so it also has real
#      roots near E_R. A sequence started from a real seed at D = 10 follows such a root
#      (Im E_D = 0) and never acquires the width. Started at D = 36 from an accurate complex
#      seed, the sequence converges to the resonance.
include(joinpath(@__DIR__, "..", "riccati_pade.jl"))
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu

function term_ref(g)
    setprecision(2000) do
        pot = Potential([1//2, 0//1, -g])
        Resonances.newton(E -> termination(pot, E; N = 8000, β = cis(-big(π) / 4)),
                          bw_seed(pot, 0); maxiter = 300)[1]
    end
end
dig(a, b) = a == b ? 999.0 : Float64(-log10(abs(a - b) / abs(b)))
row(D, E, Eref) = @printf("  D = %3d  bits %4d  dig Re %6.1f  dig Im %6.1f  Im E_D = % .6e\n",
                          D, prec_bits(D), dig(real(E), real(Eref)), dig(imag(E), imag(Eref)), imag(E))

println("(A) g = 1/20, real Float64 seed at D = 10, unit steps to D = 60")
g = 1//20; Eref = term_ref(g)
t = @elapsed seq = follow(CBig(Float64(real(Eref)), Float64(imag(Eref))), g, 0, 0, 10:60)
for (D, E) in zip(10:9+length(seq), seq)
    D % 10 == 0 && row(D, E, Eref)
end
@printf("  %.0f s\n", t)

println("\n(B) g = 1/200")
g = 1//200; Eref = term_ref(g)
seq = follow(CBig(Float64(real(Eref)), 0.0), g, 0, 0, 10:40)
println("  real seed at D = 10: sequence ends at D = $(9 + length(seq)) (Newton fails beyond)")
for (D, E) in zip(10:9+length(seq), seq)
    (D % 10 == 0 || D == 9 + length(seq)) && row(D, E, Eref)
end
t = @elapsed seq = follow(Eref, g, 0, 0, 36:70)
println("  accurate complex seed at D = 36:")
for (D, E) in zip(36:35+length(seq), seq)
    D % 10 == 0 && row(D, E, Eref)
end
@printf("  %.0f s\n", t)
