# What the width means when the potential is bounded below.
#
# Tilted double well V = ½q²(1-q)(1-q/3): the Hamiltonian on the real line has
# a real discrete spectrum. With the true-well WKB phase
#     φ(E) = (1/ħ) ∫_{q1}^{q2} p dq - (ħ/24) ∂_ε ∫_{q1}^{q2} V''/p dq,   p = √(2(ε - V)), ε = ħE,
# the wave behind the barrier is cos(w - π/4)·sin φ - sin(w - π/4)·cos φ, so the
# real level sits at
#     E_real = Re E_GS - (Γ/2) tan φ,
# while the Gamow–Siegert state (no reflected wave) replaces tan φ by i.
#
#   julia --project=research/resonances research/resonances/bounce/checks/real_spectrum.jl
using Printf, Test, BenderWu

include("../BounceBW.jl")
include("../SectorShooting.jl")
using .BounceBW, .SectorShooting

setprecision(BigFloat, 384)

const pot = Potential([1//2, -2//3, 1//6])
V(q) = q^2 * (1 - q) * (1 - q / 3) / 2
dV(q) = q - 2q^2 + 2q^3 / 3
d2V(q) = 1 - 4q + 2q^2
const X, W = BounceBW.gausslegendre(120)

function turning(ε, q)
    for _ in 1:200
        q -= (V(q) - ε) / dV(q)
    end
    return q
end

# ∫_{q1}^{q2} f(q) p(q)^s dq for s = ±1, with q = c + r sin θ removing the endpoint roots.
function well_integral(f, ε, s)
    q1, q2 = turning(ε, big(1.0)), turning(ε, big(3.0))
    c, r = (q1 + q2) / 2, (q2 - q1) / 2
    return sum(zip(X, W)) do (x, w)
        θ = BigFloat(π) * (x - 1 // 2)
        q = c + r * sin(θ)
        w * BigFloat(π) * r * cos(θ) * f(q) * sqrt(2 * (ε - V(q)))^s
    end
end

function phase(E, ħ; second_order=true)
    ε = ħ * E
    φ = well_integral(q -> 1, ε, 1) / ħ
    second_order || return φ
    δ = big(10.0)^-30
    return φ - ħ / 24 * (well_integral(d2V, ε + δ, -1) - well_integral(d2V, ε - δ, -1)) / (2δ)
end

function seed(ν, g, L)
    p = Potential(BigFloat.(pot.vcoeffs))
    A, ε = initialize_Akl_eps(p, ν, L)
    fill_Akl!(A, ε, p, ν, L)
    return bw_seed(ε, g)
end

@testset "real spectrum of the tilted double well" begin
    d = decay_series(pot, 0, 6)
    @printf("%-6s %-20s %-12s %-14s %-14s %-14s %-12s\n", "1/ħ", "Re E_GS", "Γ", "(E_real-Re E_GS)/(Γ/2)",
            "-tan φ (WKB 0)", "-tan φ (WKB 2)", "Γ series/Γ-1")
    for n in (20, 25, 30, 35, 40, 45, 50)
        ħ = 1 / big(n)
        g = sqrt(ħ)
        E0 = seed(0, g, 100)
        Egs = sector_eigenvalue(pot, g, big(π), big(π) / 3, E0)
        Ere = sector_eigenvalue(pot, g, big(π), big(0), real(Egs))
        Γ = -2imag(Egs)
        obs = (real(Ere) - real(Egs)) / (Γ / 2)
        p0 = -tan(phase(real(Egs), ħ; second_order=false))
        p2 = -tan(phase(real(Egs), ħ))
        @printf("%-6d %-20.15f %-12.4e %-22.10f %-14.10f %-14.10f %-12.2e\n", n, real(Egs), Γ, obs, p0, p2,
                width(d, g) / Γ - 1)
        @test abs(imag(Ere)) < 1e-100
        @test abs(obs - p2) < 2e-3 * (1 + p2^2)
    end
end
