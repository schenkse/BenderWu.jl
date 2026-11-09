# Termination roots versus published high-precision resonance values for the
# inverted quartic, converted to H = -½ d² + ½ x² - g x⁴:
#  * Fernández & García, Acta Polytechnica 57, 391 (2017), arXiv:1511.08799,
#    V = x² + λx⁴ with ψ'' + (E - V)ψ = 0, λ = -0.1  ⇒  g = 0.05, E = E_FG/2.
#    Riccati–Padé, Hankel determinants up to D = 429; 124 digits quoted here.
#  * Fernández, J. Phys. A 41, 065202 (2008), arXiv:0711.2289, Table 3,
#    V = x² - 2γ²x⁴, γ = 0.14  ⇒  g = γ² = 0.0196, E = E_F/2 (|Im E| quoted).
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

digits(a, b) = iszero(a - b) ? 999 : floor(Int, -log10(abs(a - b) / abs(b)))

setprecision(1200) do
    published = (
        (g = 1//20, src = "Fernández & García 2017",
         re = "0.9006729040920150248047216892102877583046033166203069831718516924034871463944702496167267900896286882529377637746473257725",
         im = "0.0066932808758001302692718750813182411229498943261696735893314097282610915605850430183935416396746724362148135740974410006"),
        (g = 49//2500, src = "Fernández 2008, Table 3",
         re = "0.968164247842059635130", im = "4.297124100601175228e-7"),
    )
    for p in published
        pot = Potential([1//2, 0//1, -p.g])
        E = newton(E -> termination(pot, E; N = 8000, β = cis(-big(π) / 4)), bw_seed(pot, 0); maxiter = 300)[1]
        Ere, Eim = parse(BigFloat, p.re) / 2, -parse(BigFloat, p.im) / 2
        println(p.src, ", g = ", p.g)
        @printf("  termination  Re E = %.60e\n               Im E = %.60e\n", real(E), imag(E))
        @printf("  published/2  Re E = %.60e\n               Im E = %.60e\n", Ere, Eim)
        @printf("  agreement: Re %d digits, Im %d digits (published values carry %d and %d digits)\n\n",
                digits(real(E), Ere), digits(imag(E), Eim),
                count(isdigit, p.re) - 1, count(isdigit, split(p.im, 'e')[1]) - 1)
    end
end
