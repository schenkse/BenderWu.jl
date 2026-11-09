# Focused tests for the resonance prototypes. Run with
#   julia --project=research/resonances research/resonances/test/runtests.jl
# Reference values come from the independent complex-scaling solver
# (reference_complex_scaling.jl, M = 400, 384 bits), not from Resonances.jl.
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Test

quartic(g) = Potential([1//2, 0//1, -g])
cubic(g) = Potential([1//2, -g])
cb(re, im) = Complex(parse(BigFloat, re), parse(BigFloat, im))

@testset "Resonances" begin
    setprecision(384) do
        @testset "β = 1 recursion matches the textbook form" begin
            # (k+2)(k+1) a_{k+2} = (2k+1-2E) a_k - 2g a_{k-4}, a_0 = 1, a_1 = 0.
            g, E = 1//10, big(3) / 7 + im * big(1) / 5
            a, _ = series_coeffs(quartic(g), E, 40; β = 1)
            b = zeros(Complex{BigFloat}, 41); b[1] = 1
            for k in 0:38
                b[k+3] = ((2k + 1 - 2E) * b[k+1] - 2g * (k ≥ 4 ? b[k-3] : 0)) / ((k + 2) * (k + 1))
            end
            @test a ≈ b rtol = 1e-100
        end

        @testset "E-derivative of the coefficients" begin
            pot, E, h = quartic(1//10), cb("0.4", "-0.04"), big(10)^-40
            a1, da = series_coeffs(pot, E, 60; β = cis(-big(π) / 4))
            a2, _ = series_coeffs(pot, E + h, 60; β = cis(-big(π) / 4))
            @test (a2 - a1) / h ≈ da rtol = 1e-30
        end

        Eq = cb("0.3974406298208545735876495640001723801102798652",
                "-0.04470614753322468681312300475722380967668971585")

        @testset "termination converges to the resonance (quartic, g = 0.1)" begin
            pot = quartic(1//10)
            E, ok, _ = resonance(pot, 0; N = 1200, β = cis(-big(π) / 4))
            @test ok
            @test abs(E - Eq) < 1e-45
            # Different admissible phase, same limit.
            E3, _, _ = resonance(pot, 0; N = 1200, β = cis(-big(π) / 3))
            @test abs(E3 - Eq) < 1e-40
            # Opposite phase gives the anti-resonance.
            Ec, _, _ = resonance(pot, 0; N = 1200, β = cis(big(π) / 4))
            @test abs(Ec - conj(Eq)) < 1e-45
        end

        @testset "real Gaussian β = 1 cannot produce a width" begin
            E, ok, _ = resonance(quartic(1//10), 0; N = 400, β = 1)
            @test ok && abs(imag(E)) < 1e-100
            @test abs(real(E) - real(Eq)) > 1e-4      # and does not converge to E_R
        end

        @testset "Dirichlet on the rotated ray agrees" begin
            pot, g = quartic(1//10), big(1) / 10
            x = 3 / sqrt(2g) * cis(big(π) / 6)
            E, ok, _ = newton(E -> dirichlet(pot, E; points = (x,), N = 900, parity = :even), Eq)
            @test ok && abs(E - Eq) < 1e-35          # WKB estimate e^{-2 Re S} ≈ 7e-38
        end

        @testset "odd excited state (quartic, g = 0.05, ν = 1)" begin
            E1 = cb("1.224167082826201754965253202091423311356907884",
                    "-0.07659753020649294662372880834929767164335034753")
            E, ok, _ = resonance(quartic(1//20), 1; N = 1200, β = cis(-big(π) / 4))
            @test ok && abs(E - E1) < 1e-45
        end
    end

    @testset "Casoratian for the cubic (g = 0.1)" begin
        setprecision(768) do
            Ec = cb("0.4843159970041175430225770422354999158523493582",
                    "-8.060209500066781935059369758044881819019764752e-6")
            E, ok, _ = resonance(cubic(1//10), 0; N = 800, β = cis(-big(π) / 5), method = :casoratian)
            @test ok && abs(E - Ec) < 1e-45
        end
    end

    @testset "small-g width matches the one-instanton formula" begin
        # Validation only: -Im E₀ / [√(2/(πg)) e^{-1/(3g)} (1 - 95g/24)] = 1 + O(g²).
        setprecision(800) do
            g = big(1) / 1000
            E, ok, _ = resonance(quartic(1//1000), 0; N = 1500, β = cis(-big(π) / 4))
            r = -imag(E) / (sqrt(2 / (big(π) * g)) * exp(-1 / (3g)) * (1 - 95g / 24))
            @test ok && abs(r - 1) < 2e-5           # measured c₂ g² ≈ -1.2e-5
        end
    end
end
