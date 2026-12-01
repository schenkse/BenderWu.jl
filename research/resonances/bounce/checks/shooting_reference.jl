# The shooting solver against resonance energies established in the first
# report (../../report.md, sections 7.1 and 7.2; the quartic value at g = 0.05
# agrees there with Fernández and García (2017) to 118 digits).
#
#   julia --project=research/resonances research/resonances/bounce/checks/shooting_reference.jl
using Printf, Test, BenderWu

include("../SectorShooting.jl")
using .SectorShooting

setprecision(BigFloat, 320)

function seed(pot, g, L)
    p = Potential(BigFloat.(pot.vcoeffs))
    A, ε = initialize_Akl_eps(p, 0, L)
    fill_Akl!(A, ε, p, 0, L)
    return bw_seed(ε, g)
end

const quartic = Potential([1//2, 0//1, -1//1])     # H = -½∂² + ½x² - g²x⁴
const cubic = Potential([1//2, -1//1])             # H = -½∂² + ½x² - g x³
const REFERENCE = [
    (quartic, sqrt(big(1) / 10), 7big(π) / 6, big(π) / 6,
     "0.3974406298208545735876495640001723801103", "-4.470614753322468681312300475722380967669e-2"),
    (quartic, sqrt(big(1) / 20), 7big(π) / 6, big(π) / 6,
     "0.4503364520460075124023608446051438791523", "-3.346640437900065134635937540659120561475e-3"),
    (cubic, big(1) / 10, big(π), big(π) / 5,
     "0.48431599700411754302", "-8.0602095000667819351e-6"),
]

@testset "shooting solver vs first-report resonances" begin
    for (pot, g, θL, θR, re, im) in REFERENCE
        E = sector_eigenvalue(pot, g, θL, θR, seed(pot, g, 80))
        dre = abs(real(E) / parse(BigFloat, re) - 1)
        dim = abs(imag(E) / parse(BigFloat, im) - 1)
        @printf("g = %.6f  E = %.30f %+.30e i   rel. dev. Re %.1e, Im %.1e\n", g, real(E), imag(E), dre, dim)
        digits = length(re) - 2
        @test dre < big(10.0)^(1 - digits)
        @test dim < big(10.0)^(3 - digits)
    end
end
