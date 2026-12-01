# Lateral Borel–Padé sum of the BW series around the FALSE vacuum of the tilted
# double well, compared with the Gamow–Siegert eigenvalue from sector shooting.
# Reuses the earlier research script ../../borel_pade.jl; the only input from
# BounceBW is the position S of the Borel singularity for the conformal map.
#
#   julia --project=research/resonances research/resonances/bounce/checks/borel_false_vacuum.jl
using Printf, Test, BenderWu

include("../../borel_pade.jl")
include("../BounceBW.jl")
include("../SectorShooting.jl")
using .BounceBW, .SectorShooting

const vco = [1//2, -2//3, 1//6]
const pot = Potential(vco)
const S = setprecision(() -> decay_series(pot, 0, 1).exits[1].S, BigFloat, 2048)
const TILTED = (name="tilted", vcoeffs=vco, a=S, G=identity)
const ħs = [1//20, 1//30, 1//40]

@testset "lateral Borel sum = Gamow–Siegert eigenvalue (false vacuum)" begin
    t = @elapsed base, devs = resum(TILTED, 0, ħs; K=200, P=1024)
    @printf("Borel–Padé with 200 coefficients: %.0f s\n", t)
    setprecision(BigFloat, 512) do
        d = decay_series(pot, 0, 6)
        for (ħ, Eb, dv) in zip(ħs, base, devs)
            g = sqrt(BigFloat(ħ))
            Eg = sector_eigenvalue(pot, g, big(π), big(π) / 3, real(Eb))
            spread = maximum(abs(last(x)) for x in dv)
            @printf("ħ = %-5s Borel  %.30f %+.24e i   (spread of variants %.1e)\n", string(ħ), real(Eb), imag(Eb), spread)
            @printf("          sector %.30f %+.24e i\n", real(Eg), imag(Eg))
            @printf("          |Δ Re| = %.1e, |Δ Im|/|Im| = %.1e, Γ series/Γ - 1 = %.1e\n",
                    abs(real(Eb) - real(Eg)), abs(imag(Eb) / imag(Eg) - 1), width(d, g) / (-2imag(Eg)) - 1)
            @test abs(Eb - Eg) < 100 * max(spread, big(10.0)^-40)
            @test abs(imag(Eb) / imag(Eg) - 1) < 1e-6
        end
    end
end
