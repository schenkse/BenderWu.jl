# Width series versus Gamow–Siegert eigenvalues from the independent shooting
# solver. Neither side uses the other: the eigenvalue search starts from the
# real, optimally truncated BW sum and never sees the width formula.
#
#   julia --project=research/resonances research/resonances/bounce/checks/sectors.jl
using Printf, Test, BenderWu

include("../BounceBW.jl")
include("../SectorShooting.jl")
include("cases.jl")
using .BounceBW, .SectorShooting

setprecision(BigFloat, 640)
const M = 7                         # coefficients f_0 … f_7; f_7 only tests the remainder

function seed(pot, ν, g, L)
    p = Potential(BigFloat.(pot.vcoeffs))
    A, ε = initialize_Akl_eps(p, ν, L)
    fill_Akl!(A, ε, p, ν, L)
    return bw_seed(ε, g)
end

@testset "width series vs sector eigenvalues" begin
    for c in CASES, ν in (c.name in ("cubic", "tilted double well (false vacuum)") ? (0, 1, 2) : (0,))
        d = decay_series(c.pot, ν, M)
        S = minimum(e.S for e in d.exits)
        @printf("\n%s, ν = %d   V = %s   (S = %.10f)\n", c.name, ν, c.formula, S)
        @printf("  %-7s %-22s %-13s %-10s %-10s %-10s %-10s %-22s\n", "1/ħ", "Re E", "Γ (shooting)",
                "err M=0", "err M=2", "err M=4", "err M=6", "remainder/ħ⁷ → f₇")
        errs = Float64[]
        for target in (10, 20, 40, 80)
            n = ceil(Int, target / S)
            ħ = 1 // big(n)
            g = sqrt(BigFloat(ħ))
            t = @elapsed E = sector_eigenvalue(c.pot, g, c.θL, c.θR, seed(c.pot, ν, g, 2 * target + 40))
            Γ = -2imag(E)
            err(o) = Float64(width(d, g; order=o) / Γ - 1)
            # remainder of the dominant exit after M - 1 = 6 orders, in units of ħ⁷
            lead = sum(e.K * g^(-2ν - 1) * exp(-e.S / g^2) for e in d.exits)
            rem = Float64((Γ - width(d, g; order=6)) / lead / BigFloat(ħ)^7)
            @printf("  %-7d %-22.18f %-13.6e %-10.2e %-10.2e %-10.2e %-10.2e %-12.5g (%.1f s)\n",
                    n, real(E), Γ, err(0), err(2), err(4), err(6), rem, t)
            push!(errs, abs(err(6)))
        end
        f7 = Float64(d.exits[argmin([e.S for e in d.exits])].f[8])
        @printf("  f₇ = %.5g\n", f7)
        @test errs[end] < 1e-6
        flush(stdout)
        @test issorted(errs; rev=true)
    end
end
