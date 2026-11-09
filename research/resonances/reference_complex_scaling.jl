# Independent reference solver for resonances of
#
#   quartic: H = -½ d²/dx² + ½ x² - g x⁴      (escape to x → ±∞)
#   cubic:   H = -½ d²/dx² + ½ x² - g x³      (escape to x → +∞)
#
# via uniform complex scaling x → e^{iθ} x in a harmonic-oscillator (Hermite-function)
# basis of real frequency Ω. Resonances E = E_R - iΓ/2 (Im E < 0) are the θ-independent
# eigenvalues of the complex-symmetric banded matrix
#
#   H_θ = e^{-2iθ} ½ p² + e^{2iθ} ½ x² - g e^{4iθ} x⁴    (quartic)
#   H_θ = e^{-2iθ} ½ p² + e^{2iθ} ½ x² - g e^{3iθ} x³    (cubic).
#
# Window of θ. The outgoing wave ψ ~ exp(i∫p dx) becomes square integrable on the ray
# x = e^{iθ} r iff its WKB exponent acquires a negative real part:
#   quartic, x → ±∞: i e^{3iθ} r³                       → sin(3θ) > 0   → 0 < θ < π/3,
#   cubic, x → +∞:   i e^{5iθ/2} r^{5/2}                → sin(5θ/2) > 0 → 0 < θ < 2π/5,
#   cubic, x → -∞ (bound side, decay -e^{5iθ/2}|r|^{5/2}) → cos(5θ/2) > 0 → θ < π/5,
# so the cubic needs 0 < θ < π/5. At θ = 0 the matrix is real symmetric (no resonance);
# θ → -θ complex-conjugates the matrix and gives the incoming solutions E* (Im E > 0).
# `main()` checks the window numerically.
#
# Numerics: the matrix is built in arbitrary precision (BigFloat). The eigenvalue is
# located with a Float64 dense `eigvals`, then refined in BigFloat by inverse iteration
# followed by Rayleigh-quotient iteration with the complex-symmetric (bilinear,
# unconjugated) quotient vᵀHv / vᵀv, using a banded LU with partial pivoting.
# Pass g exactly (Rational or BigFloat): a Float64 literal 0.1 differs from 1/10 by 6e-18.
#
# Run:  julia --project=research/resonances research/resonances/reference_complex_scaling.jl

using LinearAlgebra
using Printf

"""
    qpow_column(T, k, n)

Matrix elements ⟨n+d| qᵏ |n⟩ for d = -k:k (stored at index d+k+1), q = a + a†, computed
on the infinite HO basis, so truncating afterwards gives the exact projection P qᵏ P.
"""
function qpow_column(::Type{T}, k::Int, n::Int) where {T}
    c = zeros(T, 2k + 1)
    c[k+1] = one(T)
    for _ in 1:k
        c2 = zeros(T, 2k + 1)
        for d in -k:k
            m = n + d
            (m < 0 || iszero(c[d+k+1])) && continue
            m ≥ 1 && (c2[d+k] += sqrt(T(m)) * c[d+k+1])       # a |m⟩ = √m |m-1⟩
            c2[d+k+2] += sqrt(T(m + 1)) * c[d+k+1]            # a†|m⟩ = √(m+1) |m+1⟩
        end
        c = c2
    end
    return c
end

"""
    hamiltonian_band(T, potential, g, θ, Ω, M; parity=nothing)

Complex-scaled Hamiltonian H_θ on HO states n = 0:M-1 of frequency Ω, in arithmetic `T`
(Float64 or BigFloat). For the quartic, `parity = 0` or `1` keeps only n ≡ parity mod 2.
Uses x = (a + a†)/√(2Ω), p² = (Ω/2)(2N + 1 - a² - a†²). Returns the upper band `B` of
the complex-symmetric matrix, B[i, k+1] = H[i, i+k] for k = 0:b (b = half-bandwidth).
"""
function hamiltonian_band(::Type{T}, potential::Symbol, g, θ, Ω, M::Int;
                          parity::Union{Nothing,Int}=nothing) where {T}
    g, θ, Ω = T(g), T(θ), T(Ω)
    if potential === :quartic
        kpow, cpot = 4, -g * cis(4θ)
    elseif potential === :cubic
        parity === nothing || throw(ArgumentError("the cubic has no parity symmetry"))
        kpow, cpot = 3, -g * cis(3θ)
    else
        throw(ArgumentError("potential must be :quartic or :cubic"))
    end
    step = parity === nothing ? 1 : 2
    ns = parity === nothing ? (0:M-1) : (parity:2:M-1)
    b = kpow ÷ step
    ckin, cho = cis(-2θ) / 2, cis(2θ) / 2
    B = zeros(Complex{T}, length(ns), b + 1)
    for (i, n) in enumerate(ns)
        x2 = qpow_column(T, 2, n) ./ (2Ω)
        xk = qpow_column(T, kpow, n) ./ sqrt(2Ω)^kpow
        for k in 0:min(b, length(ns) - i)
            d = k * step                                   # element ⟨n+d| H |n⟩
            p2 = d == 0 ? Ω * (n + one(T) / 2) :
                 d == 2 ? -Ω / 2 * sqrt(T(n + 1) * (n + 2)) : zero(T)
            x2d = d ≤ 2 ? x2[d+3] : zero(T)
            B[i, k+1] = ckin * p2 + cho * x2d + cpot * xk[d+kpow+1]
        end
    end
    return B
end

"Dense copy of the complex-symmetric band matrix `B` (used for the Float64 eigvals)."
function band_to_dense(B::AbstractMatrix)
    n, b1 = size(B)
    A = zeros(eltype(B), n, n)
    for i in 1:n, k in 0:min(b1 - 1, n - i)
        A[i, i+k] = A[i+k, i] = B[i, k+1]
    end
    return A
end

"""
    band_solve(B, σ, r)

Solve (H - σ) x = r for the complex-symmetric band matrix `B` (see `hamiltonian_band`)
by Gaussian elimination with partial pivoting; working row i stores columns i-b:i+2b.
"""
function band_solve(B::AbstractMatrix{S}, σ, r::AbstractVector) where {S}
    n, b1 = size(B)
    b = b1 - 1
    col(i, j) = j - i + b + 1                           # W[i, col(i, j)] = A[i, j]
    W = zeros(S, n, 3b + 1)
    for i in 1:n, j in max(1, i - b):min(n, i + b)
        W[i, col(i, j)] = j ≥ i ? B[i, j-i+1] : B[j, i-j+1]
    end
    for i in 1:n
        W[i, b+1] -= σ
    end
    x = S.(r)
    for k in 1:n
        p, amax = k, abs(W[k, b+1])
        for i in k+1:min(n, k + b)
            a = abs(W[i, col(i, k)])
            a > amax && ((p, amax) = (i, a))
        end
        if p != k
            for j in k:min(n, k + 2b)
                W[k, col(k, j)], W[p, col(p, j)] = W[p, col(p, j)], W[k, col(k, j)]
            end
            x[k], x[p] = x[p], x[k]
        end
        for i in k+1:min(n, k + b)
            iszero(W[i, col(i, k)]) && continue
            l = W[i, col(i, k)] / W[k, b+1]
            for j in k+1:min(n, k + 2b)
                W[i, col(i, j)] -= l * W[k, col(k, j)]
            end
            x[i] -= l * x[k]
        end
    end
    for k in n:-1:1
        s = x[k]
        for j in k+1:min(n, k + 2b)
            s -= W[k, col(k, j)] * x[j]
        end
        x[k] = s / W[k, b+1]
    end
    return x
end

"y = H v for the complex-symmetric band matrix `B`."
function band_mul(B::AbstractMatrix, v::AbstractVector)
    n, b1 = size(B)
    y = zero.(v)
    for i in 1:n, k in 0:min(b1 - 1, n - i)
        y[i] += B[i, k+1] * v[i+k]
        k > 0 && (y[i+k] += B[i, k+1] * v[i])
    end
    return y
end

"""
    rqi(B, σ; inverse_steps=3, maxit=30, tol=eps^0.9)

Refine the eigenvalue of `B` closest to the shift `σ`: a few inverse-iteration steps with
fixed σ, then Rayleigh-quotient iteration with the bilinear quotient vᵀHv / vᵀv (exact
left eigenvector of a complex-symmetric matrix, hence cubic convergence). Returns
(λ, v, iterations); stops when |Δλ| ≤ tol·max(1, |λ|).
"""
function rqi(B::AbstractMatrix{S}, σ; inverse_steps=3, maxit=30,
             tol=eps(real(S))^0.9) where {S}
    v = ones(S, size(B, 1))
    λ = S(σ)
    for _ in 1:inverse_steps
        v = band_solve(B, λ, v)
        v ./= norm(v)
    end
    for it in 1:maxit
        λnew = transpose(v) * band_mul(B, v) / (transpose(v) * v)
        abs(λnew - λ) ≤ tol * max(1, abs(λnew)) && return (λnew, v, it)
        λ = λnew
        v = band_solve(B, λ, v)
        v ./= norm(v)
    end
    @warn "RQI did not converge" λ
    return (λ, v, maxit)
end

"""
    resonance(potential, g, ν; θ, M, Ω=1, prec=256, guess=nothing)

Resonance eigenvalue E (Im E < 0) of the quartic (`:quartic`) or cubic (`:cubic`)
oscillator with coupling g > 0, by complex scaling with angle θ in a basis of HO
functions n = 0:M-1 of frequency Ω (for the quartic only the parity of ν, ≈ M/2
functions), at `prec` bits of BigFloat precision (`prec = 53` runs in Float64).

The eigenvalue is selected from a Float64 dense diagonalisation as the one closest to
`guess` (default: lowest-order perturbation theory for level ν), then refined by `rqi`.
Returns (E, κ, its) with κ = ‖v‖²/|vᵀv| the eigenvalue condition number.
"""
function resonance(potential::Symbol, g, ν::Int; θ, M::Int, Ω=1, prec::Int=256,
                   guess=nothing)
    par = potential === :quartic ? ν % 2 : nothing
    if guess === nothing
        gf = Float64(g)
        guess = potential === :quartic ? ν + 0.5 - 0.75gf * (2ν^2 + 2ν + 1) :
                ν + 0.5 - gf^2 / 8 * (30ν^2 + 30ν + 11)
    end
    B64 = hamiltonian_band(Float64, potential, g, θ, Ω, M; parity=par)
    ev = eigvals(band_to_dense(B64))
    σ = ev[argmin(abs.(ev .- guess))]
    prec == 53 && return _result(rqi(B64, σ))
    return setprecision(BigFloat, prec) do
        B = hamiltonian_band(BigFloat, potential, g, θ, Ω, M; parity=par)
        _result(rqi(B, Complex{BigFloat}(σ)))
    end
end

_result((λ, v, its)) = (E=λ, κ=Float64(norm(v)^2 / abs(transpose(v) * v)), its=its)

# ---------------------------------------------------------------------------------------
# Tables: θ window, converged resonances with convergence evidence, precision needed,
# and comparison with the leading one-instanton formulas.
# ---------------------------------------------------------------------------------------

const THETAS = Dict(:quartic => (π / 6, 0.3), :cubic => (π / 10, 0.2))
const CASES = [[(:quartic, g, ν) for g in (1 // 10, 1 // 20, 1 // 50, 1 // 100) for ν in 0:2];
               [(:quartic, 1 // 200, 0)];
               [(:cubic, g, ν) for g in (1 // 10, 7 // 100, 1 // 20) for ν in 0:1]]

"Number of leading significant digits on which `x` and `y` agree (capped at `cap`)."
agree(x, y; cap=70) = iszero(x - y) ? cap :
                      clamp(floor(Int, -log10(Float64(abs(x - y) / abs(x)))), 0, cap)

"Leading one-instanton formula for -Im E₀ (quartic: √(2/πg) e^{-1/3g}; cubic: e^{-2/15g²}/(√π g))."
function asymptotic_width(potential, g)
    g = BigFloat(g)
    potential === :quartic ? sqrt(2 / (π * g)) * exp(-1 / (3g)) :
                             exp(-2 / (15g^2)) / (sqrt(BigFloat(π)) * g)
end

"θ scan: E for θ inside/outside the window, as deviation from the in-window reference."
function theta_window_table()
    println("θ window (M = 200 and 400, 128 bits): agreeing digits of Re E / Im E with the reference")
    scans = ((:quartic, 1 // 20, (-0.3, 0.0, 0.05, 0.1, π / 6, 0.8, 0.95, 1.0, 1.1)),
             (:cubic, 1 // 10, (-0.2, 0.0, 0.05, 0.1, π / 10, 0.5, 0.6, 0.66, 0.7)))
    for (pot, g, θs) in scans
        ref = resonance(pot, g, 0; θ=THETAS[pot][1], M=400, prec=128).E
        @printf("  %s g = %g, ν = 0, reference E = %s\n", pot, Float64(g), ComplexF64(ref))
        for θ in θs
            E2, E4 = (resonance(pot, g, 0; θ=θ, M=M, prec=128).E for M in (200, 400))
            @printf("    θ = %6.3f   E(M=400) = %-44s  M=200: %2d/%2d   M=400: %2d/%2d\n",
                    θ, ComplexF64(E4), agree(real(ref), real(E2)), agree(imag(ref), imag(E2)),
                    agree(real(ref), real(E4)), agree(imag(ref), imag(E4)))
        end
    end
    println()
end

"""
Converged resonances. Reference: θ₁, M = 400, 256 bits. Trusted digits = agreement with
(θ₂, M = 400, 256 bits) and with (θ₁, M = 400, 384 bits); printed values are capped at 40.
"""
function resonance_table(; Ms=(100, 200, 400), prec=256, prec2=384, cap=40)
    println("Resonances (Ω = 1; θ₁ = π/6, θ₂ = 0.3 quartic; θ₁ = π/10, θ₂ = 0.2 cubic)")
    println("evidence = agreeing digits Re/Im with the reference for M = 100, 200 (θ₁), θ₂, 384 bits")
    results = Dict{Any,Any}()
    for (pot, g, ν) in CASES
        θ1, θ2 = THETAS[pot]
        t = @elapsed begin
            EM = [resonance(pot, g, ν; θ=θ1, M=M, prec=prec).E for M in Ms]
            Eθ = resonance(pot, g, ν; θ=θ2, M=Ms[end], prec=prec).E
            Ep = resonance(pot, g, ν; θ=θ1, M=Ms[end], prec=prec2).E
        end
        E = EM[end]
        dre = min(agree(real(E), real(Eθ)), agree(real(E), real(Ep)))
        dim = min(agree(imag(E), imag(Eθ)), agree(imag(E), imag(Ep)))
        results[(pot, g, ν)] = E
        @printf("%s g = %g, ν = %d   (trusted digits Re %d, Im %d; %.2f s)\n",
                pot, Float64(g), ν, dre, dim, t)
        @printf("  Re E = %.*e\n", clamp(dre, 1, cap) - 1, real(E))
        @printf("  Im E = %.*e\n", clamp(dim, 1, cap) - 1, imag(E))
        ev = [(agree(real(E), real(x)), agree(imag(E), imag(x))) for x in (EM[1:end-1]..., Eθ, Ep)]
        println("  evidence: ", join(("$(a)/$(b)" for (a, b) in ev), ", "))
    end
    println()
    return results
end

"Correct digits of Re E / Im E versus working precision (M = 200, θ₁; reference 384 bits)."
function precision_table()
    println("Precision needed (M = 200): correct digits Re/Im vs bits (53 = Float64)")
    precs = (53, 64, 96, 128, 160, 192, 256)
    println("  case                 ", join((@sprintf("%5d", p) for p in precs), "  "))
    for (pot, g) in ((:quartic, 1 // 10), (:quartic, 1 // 100), (:quartic, 1 // 200),
                     (:cubic, 1 // 10), (:cubic, 1 // 20))
        ref = resonance(pot, g, 0; θ=THETAS[pot][1], M=200, prec=384).E
        cols = map(precs) do p
            E = resonance(pot, g, 0; θ=THETAS[pot][1], M=200, prec=p).E
            @sprintf("%2d/%-2d", agree(real(ref), real(E)), agree(imag(ref), imag(E)))
        end
        @printf("  %-7s g = %-6g ν=0  %s\n", pot, Float64(g), join(cols, "  "))
    end
    println()
end

"Ratio -Im E₀ / (leading one-instanton formula) and the first known correction."
function asymptotic_table(results)
    println("-Im E₀ / leading formula   (expected 1 - 95g/24 quartic, 1 - 169g²/16 cubic)")
    setprecision(BigFloat, 256) do
        for (pot, g, ν) in CASES
            ν == 0 || continue
            ratio = -imag(results[(pot, g, ν)]) / asymptotic_width(pot, g)
            gf = Float64(g)
            first = pot === :quartic ? 1 - 95gf / 24 : 1 - 169gf^2 / 16
            @printf("  %-7s g = %-6g  ratio = %.12f   first-order expectation %.6f\n",
                    pot, gf, ratio, first)
        end
    end
    println()
end

function main()
    t = @elapsed begin
        theta_window_table()
        results = resonance_table()
        precision_table()
        asymptotic_table(results)
    end
    @printf("total time %.1f s (%d threads)\n", t, Threads.nthreads())
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
