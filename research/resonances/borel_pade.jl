# Lateral Borel–Padé resummation of Bender–Wu series for metastable oscillators.
#
# Independent cross-check of resonance energies E = E_R - iΓ/2 (Im E < 0) of
#
#   quartic: H = -½∂² + ½x² - g x⁴,  series in G = g,   Borel singularity a = 1/3
#   cubic:   H = -½∂² + ½x² - g x³,  series in G = g²,  Borel singularity a = 2/15
#
# The perturbative coefficients come from BenderWu.fill_Akl!. The conformal
# map, Padé approximants and quadrature are implemented here in BigFloat.
#
# Method, for E_ν(G) = Σ_k c_k G^k with non-alternating c_k ~ -a^(-k) Γ(k+ν+1/2):
#   1. Borel–Leroy transform B(t) = Σ_{k≥1} c_k t^k / (k+b)! with b = ν, so the
#      leading singularity is B ~ (1 - t/a)^(-1/2) for every level ν.
#   2. Conformal map of the cut plane C \ [a, ∞) onto the unit disk,
#      t = 4a w/(1+w)²,  w = (1 - √(1-t/a)) / (1 + √(1-t/a)).
#      Both lips of the cut go to the unit circle, t = a to w = 1, and
#      (1 - t/a)^(-1/2) = (1+w)/(1-w) becomes a simple pole at w = 1.
#   3. Diagonal Padé [M/M] in w of the re-expanded series Σ_n d_n w^n.
#   4. Laplace transform E = c_0 + ∫ ds s^b e^{-s} B(G s) along the ray
#      arg s = θ > 0 (lateral sum above the cut). This gives Im E < 0.
#
# Ray angle. The Padé approximants have strings of poles inside the disk at
# Re t ≈ 1.5–3 that start near the images of the multi-instanton points t = n a
# and run into the upper half t-plane, up to arg t ≈ 0.9 (quartic ν = 0) or
# ≈ 1.25 (ν = 2), with residues that fall off with arg t. A ray crossing them
# picks up spurious terms ~ e^{-Re t/G}. We therefore use θ = 1.4 rad, where
# the result no longer depends on θ, b or the Padé order.
#
# Error estimates come from varying the number of coefficients, the Padé
# type, the ray angle and the working precision.
#
# Run: julia --project=research/resonances research/resonances/borel_pade.jl

using BenderWu
using LinearAlgebra
using Printf

# Models: package coefficients (V = x²/2 - x⁴ or x²/2 - x³), Borel singularity
# `a` in the variable G, the map g ↦ G, and the large-order constant C(ν) of
# c_k ≈ C a^(-k) Γ(k+ν+1/2), checked (not used) in `main`. The cubic C is for ν = 0.
const QUARTIC = (name = "quartic", vcoeffs = [1//2, 0//1, -1//1], a = 1//3, G = g -> g,
                 C = ν -> -sqrt(6 / BigFloat(π)^3) * big(12)^ν / factorial(ν),
                 Clabel = "-√(6/π³) 12^ν/ν!")
const CUBIC = (name = "cubic", vcoeffs = [1//2, -1//1], a = 2//15, G = g -> g^2,
               C = ν -> -sqrt(BigFloat(15) / 2) / BigFloat(π)^(3//2),
               Clabel = "-√(15/2)/π^(3/2)")

"""
    series_coeffs(vcoeffs, ν, K)

Coefficients `c[k+1]` (k = 0…K) of E_ν(G) = Σ c_k G^k, computed with `fill_Akl!`.
The package expands H(λ) = -½∂² + V(λx)/λ² in λ. For V = x²/2 - x⁴ and
V = x²/2 - x³ the energy is even in λ and the coefficient of G^k = λ^(2k) is
ε_(2k). For BigFloat coefficients call this inside `setprecision`.
"""
function series_coeffs(vcoeffs, ν, K)
    pot = Potential(vcoeffs)
    Akl, ε = initialize_Akl_eps(pot, ν, 2K)
    fill_Akl!(Akl, ε, pot, ν, 2K)
    return ε[1:2:2K+1]
end

# Memo of `series_coeffs` per (model, ν, K, precision); 300 orders take 15–60 s.
const COEFFS = Dict{Any,Vector{BigFloat}}()

"""BigFloat coefficients of `model` in the current precision, memoized in `COEFFS`."""
model_coeffs(model, ν, K) = get!(COEFFS, (model.name, ν, K, precision(BigFloat))) do
    series_coeffs(BigFloat.(model.vcoeffs), ν, K)
end

"""
    conformal_coeffs(c, a, b)

Taylor coefficients d_n (n = 0…K) in w of the Borel–Leroy transform
B(t) = Σ_{k=1}^K c_k t^k / (k+b)! after substituting t = 4a w/(1+w)², using
(4a w)^k (1+w)^(-2k) = Σ_n (4a)^k (-1)^(n-k) binom(n+k-1, n-k) w^n.
The alternating sum cancels about 200 digits at K = 300, hence the high
working precision.
"""
function conformal_coeffs(c, a, b)
    K = length(c) - 1
    x = [c[k+1] * (4a)^k / factorial(big(k + b)) for k in 0:K]
    d = zeros(eltype(x), K + 1)
    for n in 1:K, k in 1:n
        term = x[k+1] * binomial(big(n + k - 1), big(n - k))
        d[n+1] += isodd(n - k) ? -term : term
    end
    return d
end

"""
    pade(d, L, M)

Padé approximant [L/M] of Σ_n d_n w^n from d_0…d_(L+M). Returns the numerator
`p` (degree L) and denominator `q` (degree M, q_0 = 1); `q` solves the
Toeplitz system Σ_j q_j d_(n-j) = 0 for n = L+1…L+M by LU.
"""
function pade(d, L, M)
    L + M + 1 <= length(d) || throw(ArgumentError("[$L/$M] needs $(L+M+1) coefficients"))
    T = eltype(d)
    dn(n) = n < 0 ? zero(T) : d[n+1]
    A = [dn(L + i - j) for i in 1:M, j in 1:M]
    q = [one(T); A \ [-dn(L + i) for i in 1:M]]
    p = [sum(q[j+1] * dn(n - j) for j in 0:min(n, M)) for n in 0:L]
    return p, q
end

"""Evaluate the polynomial Σ c[j+1] z^j by Horner's rule."""
horner(c, z) = foldr((cj, acc) -> muladd(acc, z, cj), c; init = zero(z))

"""
    conformal_w(t, a)

Image of t under the map of C \\ [a, ∞) onto the unit disk. The principal
branch of √ is continuous along rays with 0 < arg t < π.
"""
function conformal_w(t, a)
    s = sqrt(1 - t / a)
    return (1 - s) / (1 + s)
end

"""
    ray_integral(f, θ, T; tol)

∫_0^∞ f(r e^{iθ}) e^{iθ} dr in precision `T`, for f decaying like e^{-r cos θ}.
Uses the double-exponential substitution r = exp(τ - e^{-τ}) and the
trapezoidal rule, halving the step until successive sums differ by < `tol`.
Returns `(value, last change)`.
"""
function ray_integral(f, θ, ::Type{T}; tol, h0 = 1/8, maxlevel = 9) where {T}
    eiθ = cis(T(θ))
    nd = -log(T(tol))                          # natural-log digits
    τlo = -log(nd) - 1                         # r(τlo) ≈ exp(-e·nd)
    τhi = log((nd + 40) / cos(T(θ))) + 1       # e^{-r cos θ} far below tol
    node(τ) = (r = exp(τ - exp(-τ)); f(r * eiθ) * r * (1 + exp(-τ)))
    h = T(h0)
    n = ceil(Int, (τhi - τlo) / h)
    S = h * sum(node(τlo + j * h) for j in 0:n)
    for _ in 1:maxlevel
        h /= 2
        Snew = S / 2 + h * sum(node(τlo + (2j - 1) * h) for j in 1:n)
        n *= 2
        δ = abs(Snew - S)
        S = Snew
        δ < tol && return eiθ * S, δ
    end
    @warn "ray_integral not converged" θ
    return eiθ * S, T(Inf)
end

"""
    lateral_borel(p, q, c0, a, b, G, θ; tol)

Lateral Borel–Laplace sum c_0 + ∫_0^{∞e^{iθ}} ds s^b e^{-s} B(G s) with the
conformal Padé approximant B(t) ≈ p(w)/q(w), w = conformal_w(t, a). θ > 0 sums
above the cut on [a/G, ∞). Returns `(E, quadrature error estimate)`.
"""
function lateral_borel(p, q, c0, a, b, G, θ; tol = big(10.0)^-60)
    f(s) = (w = conformal_w(G * s, a); s^b * exp(-s) * horner(p, w) / horner(q, w))
    I, δ = ray_integral(f, θ, typeof(G); tol)
    return c0 + I, δ
end

"""
    resum(model, ν, gs; K, P, ΔK, ΔP, θ0, θs)

Resummed E_ν at couplings `gs` with error estimates. The base value uses K
coefficients, Padé [K/2, K/2], ray angle `θ0` and `P` bits. The variations are
K - ΔK coefficients (diagonal Padé), near-diagonal [M±1/M∓1], other angles
`θs`, and P + ΔP bits. Returns `(base, deviations)`: `base[i]` is the complex
energy at `gs[i]` and `deviations[i]` a list of `label => E_variant - E_base`.
"""
function resum(model, ν, gs; K = 300, P = 1024, ΔK = 50, ΔP = 512,
               θ0 = 1.4, θs = (1.3, 1.5))
    M = K ÷ 2
    # All work at one precision; returns label => energies for every g.
    function run(prec, variants)
        setprecision(BigFloat, prec) do
            c = model_coeffs(model, ν, K)
            a = BigFloat(model.a)
            d = conformal_coeffs(c, a, ν)
            cache = Dict{Tuple{Int,Int,Int},Any}()
            map(variants) do (label, Kv, L, Mv, θ)
                p, q = get!(cache, (Kv, L, Mv)) do
                    pade(d[1:Kv+1], L, Mv)
                end
                label => [lateral_borel(p, q, c[1], a, ν, BigFloat(model.G(g)), θ)[1]
                          for g in gs]
            end
        end
    end
    variants = [("base", K, M, M, θ0),
                ("K-$ΔK", K - ΔK, M - ΔK ÷ 2, M - ΔK ÷ 2, θ0),
                ("[M+1/M-1]", K, M + 1, M - 1, θ0),
                ("[M-1/M+1]", K, M - 1, M + 1, θ0)]
    append!(variants, [(@sprintf("θ=%.2f", θ), K, M, M, θ) for θ in θs])
    res = run(P, variants)
    push!(res, "P+$ΔP" => last(only(run(P + ΔP, variants[1:1]))))
    base = last(res[1])
    devs = [[first(r) => last(r)[i] - base[i] for r in res[2:end]] for i in eachindex(gs)]
    return base, devs
end

"""Γ(m + 1/2) = √π (2m)! / (4^m m!) in the current BigFloat precision."""
gamma_half(m) = sqrt(BigFloat(π)) * factorial(big(2m)) / (big(4)^m * factorial(big(m)))

"""
    richardson(s, k, N)

N-th order Richardson extrapolation of s(k) = s_∞ + Σ_j α_j / k^j from
s(k), …, s(k+N).
"""
richardson(s, k, N) =
    sum(s(k + j) * big(k + j)^N * (-1)^(N + j) / (factorial(big(j)) * factorial(big(N - j)))
        for j in 0:N)

"""
    large_order(c, a, ν, C; ks, Ns)

Richardson checks of c_k ≈ C a^(-k) Γ(k+ν+1/2) (1 + d₁/k + …):
c_k/(k c_(k-1)) → 1/a, k(a c_k/(k c_(k-1)) - 1) → ν - 1/2,
R_k = c_k/(C a^(-k) Γ(k+ν+1/2)) → 1 and k(R_k - 1) → d₁. Prints the
extrapolations for every (k, N) and returns d₁ from the largest pair.
"""
function large_order(c, a, ν, C; ks, Ns = (10, 20))
    a = BigFloat(a)
    R(k) = c[k+1] * a^k / (C * gamma_half(k + ν))
    seqs = [("c_k/(k c_k-1)   → 1/a", k -> c[k+1] / (k * c[k])),
            ("k(a·ratio - 1)  → ν-1/2", k -> k * (a * c[k+1] / (k * c[k]) - 1)),
            ("R_k             → 1", R),
            ("k(R_k - 1)      → d₁", k -> k * (R(k) - 1))]
    for (label, s) in seqs
        @printf("  %-24s", label)
        for k in ks, N in Ns
            @printf("  %+.15f", richardson(s, k, N))
        end
        println()
    end
    return richardson(last(seqs[end]), last(ks), last(Ns))
end

"""Print E with its Re and Im error estimates and the deviation of each variant."""
function report(name, ν, gs, base, devs)
    println("\n$name ν = $ν   (deviations: variant - base)")
    for (g, E, dv) in zip(gs, base, devs)
        δre = maximum(abs(real(last(x))) for x in dv)
        δim = maximum(abs(imag(last(x))) for x in dv)
        @printf("  g = %-6s Re E = %+.30e  ± %.1e\n", string(Float64(g)), real(E), δre)
        @printf("             Im E = %+.30e  ± %.1e  (rel %.1e)\n", imag(E), δim, δim / abs(imag(E)))
        for (label, x) in dv
            @printf("      %-10s ΔRe = %+.2e  ΔIm = %+.2e\n", label, real(x), imag(x))
        end
    end
end

# Levels and couplings g of the resummation tables.
const JOBS = [(QUARTIC, 0, [1//10, 1//20, 1//50, 1//100]),
              (QUARTIC, 1, [1//20, 1//50]),
              (QUARTIC, 2, [1//20, 1//50]),
              (CUBIC, 0, [1//10, 7//100, 1//20])]

"""
    main(; K = 300, P = 1024)

Print the convention checks, the large-order analysis, the resummed energies
with error estimates, and the ratio of -Im E to the leading semiclassical width.
"""
function main(; K = 300, P = 1024)
    # 1. Conventions: c_1 = -⟨x⁴⟩ = -3/4 (quartic); odd orders in λ vanish (cubic).
    cq = series_coeffs(QUARTIC.vcoeffs, 0, 4)
    pc = Potential(CUBIC.vcoeffs)
    println("quartic c_0…c_4 = ", cq)
    println("cubic   c_0…c_4 = ", series_coeffs(CUBIC.vcoeffs, 0, 4),
            "   ε_1, ε_3 = ", ε_l(pc, 0, 1), ", ", ε_l(pc, 0, 3))
    @assert cq[2] == -3//4

    # 2. Large-order behaviour (validation only).
    ks = (K - 80, K - 40)
    println("\nRichardson columns (k, N): ", join(["($k, $N)" for k in ks for N in (10, 20)], " "))
    d1 = Dict()
    setprecision(BigFloat, P) do
        for (model, ν, _) in JOBS
            t = @elapsed c = model_coeffs(model, ν, K)
            @printf("\n%s ν = %d: %d coefficients in %.1f s; C = %s\n", model.name, ν, K, t, model.Clabel)
            d1[(model.name, ν)] = large_order(c, model.a, ν, model.C(ν); ks)
        end
    end

    # 3. Resummation with error estimates.
    results = Dict()
    for (model, ν, gs) in JOBS
        t = @elapsed base, devs = resum(model, ν, gs; K, P)
        report(model.name, ν, gs, base, devs)
        @printf("  (%.0f s)\n", t)
        results[(model.name, ν)] = base
    end

    # 4. Width versus the semiclassical formula implied by C through the
    #    dispersion relation, W = -πC(ν) (a/G)^(ν+1/2) e^{-a/G}. This gives
    #    √(2/(πg)) e^{-1/(3g)} (quartic ν = 0) and e^{-2/(15g²)}/(√π g) (cubic).
    #    The ratio should approach 1 + (d₁/a) G.
    println("\n-Im E / W  vs  1 + (d₁/a) G")
    setprecision(BigFloat, P) do
        for (model, ν, gs) in JOBS, (g, E) in zip(gs, results[(model.name, ν)])
            G, a = BigFloat(model.G(g)), BigFloat(model.a)
            W = -BigFloat(π) * model.C(ν) * (a / G)^(ν + 1//2) * exp(-a / G)
            @printf("  %-7s ν = %d  g = %-5s  %.12f   %.12f\n", model.name, ν, string(Float64(g)),
                    -imag(E) / W, 1 + d1[(model.name, ν)] * G / a)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
