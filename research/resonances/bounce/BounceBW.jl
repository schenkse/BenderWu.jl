# Decay widths from the resummed Bender–Wu wavefunction ("BW on the bounce").
#
# Research prototype, not part of the package. See report.md in this directory.
#
# For H = -½∂ₓ² + V(gx)/g² with V(q) = ½ q² U(q), U(0) = ω², put q = g·x, ħ = g².
# The BW wavefunction ψ = exp(-(1/ħ) ∫ σ dq) obeys the Riccati equation
#
#     σ² - ħ σ' = q² U(q) - 2ħ E(ħ),      σ = Σ ħⁿ σ_n,   E = Σ ħᵐ E_m,
#
# with σ_0 = q·R, R = √U. Every σ_n is (A + R·B)/Uᵇ with Laurent polynomials
# A, B in q. E_m is fixed by Res_{q=0} σ = -ν·ħ (ordinary boundary condition at
# the minimum) and reproduces ε_{2m} of the package. The width is the outgoing
# flux of the same function continued past the first zero q_e of U, divided by
# the BW norm:
#
#     Γ_ν = ω g^{-2ν-1} e^{2κ+λ} / N · exp(-(2/ħ) Σ ħⁿ I_n),
#     I_n = finite part of ∫₀^{q_e} σ_{n,odd} dq.
#
# I_n is computed exactly by Hermite reduction: a rational number plus rational
# multiples of the periods M_j = ∫₀^{q_e} q^j dq / R  (j = -1 finite part,
# j = 0 … deg U - 2). All arithmetic is in Rational{BigInt}; only the periods
# are numbers that need a closed form or quadrature.
module BounceBW

using BenderWu: Potential, eigenstate_coeffs, ε_l

export decay_series, width, large_order, riccati, reflect

const Q = Rational{BigInt}

# ---------------------------------------------------------------------------
# Laurent polynomials Σ c[i] q^(off+i-1) with exact rational coefficients
# ---------------------------------------------------------------------------

struct Lau
    off::Int
    c::Vector{Q}
end

Lau() = Lau(0, Q[])

function lau(c::AbstractVector, off::Int=0)
    lo = findfirst(!iszero, c)
    lo === nothing && return Lau()
    hi = findlast(!iszero, c)
    return Lau(off + lo - 1, Q.(c[lo:hi]))
end

Base.iszero(p::Lau) = isempty(p.c)
mindeg(p::Lau) = p.off
maxdeg(p::Lau) = p.off + length(p.c) - 1
coef(p::Lau, k::Int) = (k < p.off || k > maxdeg(p)) ? zero(Q) : p.c[k-p.off+1]
shift(p::Lau, k::Int) = Lau(p.off + k, p.c)

function Base.:+(a::Lau, b::Lau)
    iszero(a) && return b
    iszero(b) && return a
    lo, hi = min(a.off, b.off), max(maxdeg(a), maxdeg(b))
    c = zeros(Q, hi - lo + 1)
    c[a.off-lo+1:maxdeg(a)-lo+1] .+= a.c
    c[b.off-lo+1:maxdeg(b)-lo+1] .+= b.c
    return lau(c, lo)
end

Base.:-(a::Lau) = Lau(a.off, -a.c)
Base.:-(a::Lau, b::Lau) = a + (-b)
Base.:*(s::Number, a::Lau) = iszero(s) ? Lau() : Lau(a.off, Q(s) .* a.c)

function Base.:*(a::Lau, b::Lau)
    (iszero(a) || iszero(b)) && return Lau()
    c = zeros(Q, length(a.c) + length(b.c) - 1)
    for (i, x) in enumerate(a.c), (j, y) in enumerate(b.c)
        c[i+j-1] += x * y
    end
    return lau(c, a.off + b.off)
end

deriv(p::Lau) = lau([(p.off + i - 1) * p.c[i] for i in eachindex(p.c)], p.off - 1)

# Drop all powers above q^T (used for truncated Laurent series).
trunc_above(p::Lau, T::Int) =
    maxdeg(p) ≤ T ? p : (T < p.off ? Lau() : lau(p.c[1:T-p.off+1], p.off))

# Quotient and remainder of ordinary polynomials (off ≥ 0 after shifting).
function pdivrem(a::Lau, b::Lau)
    r = zeros(Q, max(maxdeg(a) + 1, 1))
    for k in a.off:maxdeg(a)
        r[k+1] = coef(a, k)
    end
    db = maxdeg(b)
    q = zeros(Q, max(length(r) - db, 1))
    for k in length(r)-1:-1:db
        t = r[k+1] / b.c[end]
        iszero(t) && continue
        q[k-db+1] = t
        for j in b.off:db
            r[k-db+j+1] -= t * coef(b, j)
        end
    end
    return lau(q), lau(r)
end

# Polynomials α, β with α·a + β·b = 1; throws unless gcd(a, b) is constant.
function bezout(a::Lau, b::Lau)
    r0, r1 = a, b
    s0, s1 = lau([1]), Lau()
    t0, t1 = Lau(), lau([1])
    while !iszero(r1)
        q, r = pdivrem(r0, r1)
        r0, r1 = r1, r
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    end
    maxdeg(r0) == 0 || throw(ArgumentError(
        "U and U' share a root: degenerate minima (instanton case) are not covered"))
    return (1 / r0.c[1]) * s0, (1 / r0.c[1]) * t0
end

# ---------------------------------------------------------------------------
# Context: U(q), Bezout data, cached power series of U^e at q = 0
# ---------------------------------------------------------------------------

struct Ctx
    U::Lau
    dU::Lau
    α::Lau              # α·U + β·U' = 1
    β::Lau
    ω::Q
    pows::Dict{Rational{Int},Vector{Q}}
end

function Ctx(pot::Potential{Q})
    v = pot.vcoeffs
    U = lau(2 .* v)                         # V = ½ q² U,  U = 2 Σ v[n] q^(n-1)
    maxdeg(U) ≥ 1 || throw(ArgumentError("harmonic potential: nothing to decay into"))
    dU = deriv(U)
    α, β = bezout(U, dU)
    return Ctx(U, dU, α, β, pot.ω, Dict{Rational{Int},Vector{Q}}())
end

# Taylor coefficients c[k+1] of U^e at q = 0 up to q^T, for integer 2e.
# J. C. P. Miller recurrence; U(0)^e = ω^(2e) is rational.
function upow(ctx::Ctx, e::Rational{Int}, T::Int)
    c = get!(ctx.pows, e, Q[ctx.ω^Int(2e)])
    u0 = ctx.U.c[1]
    for n in length(c):T
        s = zero(Q)
        for k in 1:min(n, maxdeg(ctx.U))
            s += (k * (e + 1) - n) * coef(ctx.U, k) * c[n-k+1]
        end
        push!(c, s / (n * u0))
    end
    return c
end

# Coefficient of q^m in (Laurent polynomial p) · U^e.
function sercoef(ctx::Ctx, p::Lau, e::Rational{Int}, m::Int)
    (iszero(p) || m < p.off) && return zero(Q)
    c = upow(ctx, e, m - p.off)
    return sum(coef(p, m - k) * c[k+1] for k in 0:m-p.off; init=zero(Q))
end

# (Laurent polynomial p) · U^e as a Laurent series truncated at q^T.
function serlau(ctx::Ctx, p::Lau, e::Rational{Int}, T::Int)
    iszero(p) && return Lau()
    return lau([sercoef(ctx, p, e, m) for m in p.off:T], p.off)
end

# ---------------------------------------------------------------------------
# The algebra (A + R·B)/U^b,  R² = U
# ---------------------------------------------------------------------------

struct Alg
    b::Int
    A::Lau          # even part (rational in q)
    B::Lau          # odd part (multiplies R)
end

function raise(ctx::Ctx, x::Alg, b::Int)
    A, B = x.A, x.B
    for _ in x.b+1:b
        A, B = A * ctx.U, B * ctx.U
    end
    return Alg(b, A, B)
end

function add(ctx::Ctx, x::Alg, y::Alg, s=1)
    b = max(x.b, y.b)
    x, y = raise(ctx, x, b), raise(ctx, y, b)
    return Alg(b, x.A + s * y.A, x.B + s * y.B)
end

mul(ctx::Ctx, x::Alg, y::Alg) =
    Alg(x.b + y.b, x.A * y.A + ctx.U * (x.B * y.B), x.A * y.B + x.B * y.A)

# d/dq, using R' = U'/(2R) = R·U'/(2U).
function deriv(ctx::Ctx, x::Alg)
    U, dU, b = ctx.U, ctx.dU, x.b
    A = deriv(x.A) * U - b * (dU * x.A)
    B = deriv(x.B) * U + (1 // 2 - b) * (dU * x.B)
    return Alg(b + 1, A, B)
end

# x / (2 q R) = (B·U + R·A) / (2 q U^(b+1))
div2qR(ctx::Ctx, x::Alg) =
    Alg(x.b + 1, (1 // 2) * shift(x.B * ctx.U, -1), (1 // 2) * shift(x.A, -1))

# Cancel common factors of U to keep the polynomials small.
function cancelU(ctx::Ctx, x::Alg)
    A, B, b = x.A, x.B, x.b
    while b > 0
        qa, ra = pdivrem(shift(A, -min(A.off, 0)), ctx.U)
        qb, rb = pdivrem(shift(B, -min(B.off, 0)), ctx.U)
        (iszero(ra) && iszero(rb)) || break
        A, B, b = shift(qa, min(A.off, 0)), shift(qb, min(B.off, 0)), b - 1
    end
    return Alg(b, A, B)
end

residue(ctx::Ctx, x::Alg) =
    sercoef(ctx, x.A, -x.b // 1, -1) + sercoef(ctx, x.B, 1 // 2 - x.b, -1)

"""
    riccati(pot, ν, nmax) -> (ctx, σ, E)

Solve σ² - ħσ' = q²U - 2ħE order by order: `σ[n+1]` is σ_n for n = 0:nmax and
`E[m+1]` is E_m for m = 0:nmax-1. E_m follows from Res_{q=0} σ_n = -ν δ_{n1}
(Dunham's condition at the minimum) and equals `ε_l(pot, ν, 2m)`.
"""
function riccati(pot::Potential{Q}, ν::Int, nmax::Int)
    ctx = Ctx(pot)
    σ = Alg[Alg(0, Lau(), lau([0, 1]))]                 # σ_0 = q R
    inv_qR = Alg(1, Lau(), lau([1], -1))                # 1/(qR) = R/(qU)
    E = Q[]
    for n in 1:nmax
        T = deriv(ctx, σ[n])
        for i in 1:n-1
            T = add(ctx, T, mul(ctx, σ[i+1], σ[n-i+1]), -1)
        end
        s = div2qR(ctx, T)
        En = ctx.ω * (residue(ctx, s) + (n == 1 ? ν : 0))
        push!(E, En)
        push!(σ, cancelU(ctx, add(ctx, s, Alg(1, Lau(), En * inv_qR.B), -1)))
    end
    return ctx, σ, E
end

# ---------------------------------------------------------------------------
# Finite-part integrals by Hermite reduction
# ---------------------------------------------------------------------------

"""
    fp_integral(ctx, N, e) -> (r, c)

Finite part of ∫₀^{q_e} N(q) U(q)^e dq for a Laurent polynomial N, half-integer
e and any simple zero q_e of U, as `r + c[1]·M₋₁ + Σ_j c[j+2]·M_j` with the
periods M_j = ∫₀^{q_e} q^j U^(-1/2) dq (M₋₁ as finite part), j = 0:deg U - 2.
The finite part drops poles and logarithms at q = 0 and half-integer powers of
(q_e - q), so exact pieces contribute only minus their constant term at q = 0.
"""
function fp_integral(ctx::Ctx, N::Lau, e::Rational{Int})
    U, dU, d = ctx.U, ctx.dU, maxdeg(ctx.U)
    r = zero(Q)
    while e < -1 // 2       # N U^e = [Nα - (Nβ)'/(e+1)] U^(e+1) + d(Nβ U^(e+1))/(e+1)
        Nβ = N * ctx.β
        r -= sercoef(ctx, Nβ, e + 1, 0) / (e + 1)
        N = N * ctx.α - (1 / (e + 1)) * deriv(Nβ)
        e += 1
    end
    while e > -1 // 2
        N, e = N * U, e - 1
    end
    # d(q^k U^(1/2)) = (k q^(k-1) U + ½ q^k U') U^(-1/2) dq
    exact(k) = k * shift(U, k - 1) + (1 // 2) * shift(dU, k)
    while !iszero(N) && maxdeg(N) ≥ d - 1
        k = maxdeg(N) - d + 1
        t = coef(N, maxdeg(N)) / ((k + d // 2) * coef(U, d))
        N -= t * exact(k)
        k == 0 && (r -= t * ctx.ω)
    end
    while !iszero(N) && mindeg(N) ≤ -2
        k = mindeg(N) + 1
        t = coef(N, mindeg(N)) / (k * coef(U, 0))
        N -= t * exact(k)
        r -= t * upow(ctx, 1 // 2, -k)[-k+1]
    end
    return r, Q[coef(N, j) for j in -1:d-2]
end

# ---------------------------------------------------------------------------
# Periods: numbers that are not rational
# ---------------------------------------------------------------------------

# Gauss–Legendre nodes and weights on [0, 1] in BigFloat.
function gausslegendre(n::Int)
    x, w = zeros(BigFloat, n), zeros(BigFloat, n)
    for i in 1:n
        z = cos(BigFloat(π) * (i - 0.25) / (n + 0.5))
        dp = z
        for _ in 1:100
            p0, p1 = one(z), z
            for k in 2:n
                p0, p1 = p1, ((2k - 1) * z * p1 - (k - 1) * p0) / k
            end
            dp = n * (z * p1 - p0) / (z^2 - 1)
            dz = p1 / dp
            z -= dz
            abs(dz) < eps(BigFloat) * 16 && break
        end
        x[i], w[i] = (1 + z) / 2, 1 / ((1 - z^2) * dp^2)
    end
    return x, w
end

evalpoly_big(p::Lau, q) = sum(BigFloat(p.c[i]) * q^(p.off + i - 1) for i in eachindex(p.c))

# Smallest positive root of U (the barrier exit on the right), or nothing.
function exit_point(ctx::Ctx)
    U = ctx.U
    bound = 1 + maximum(abs, U.c) / abs(U.c[end])       # Cauchy bound
    n = 20_000
    s0 = sign(coef(U, 0))
    for i in 1:n
        b = bound * i // n
        sb = sign(sum(U.c[j] * b^(j - 1) for j in eachindex(U.c)))
        sb == s0 && continue
        lo, hi = BigFloat(bound * (i - 1) // n), BigFloat(b)
        for _ in 1:(precision(BigFloat) + 10)
            mid = (lo + hi) / 2
            sign(evalpoly_big(U, mid)) == s0 ? (lo = mid) : (hi = mid)
        end
        return (lo + hi) / 2
    end
    return nothing
end

# M₋₁ (finite part) and M_j = ∫₀^{q_e} q^j dq / R, j = 0:deg U - 2, by quadrature.
# With q = q_e (1 - t²) the inverse square root at q_e is removed exactly.
function periods(ctx::Ctx, qe::BigFloat; nodes::Int=160)
    d = maxdeg(ctx.U)
    x, w = gausslegendre(nodes)
    ω = BigFloat(ctx.ω)
    M = zeros(BigFloat, d)
    for (t, wt) in zip(x, w)
        q = qe * (1 - t^2)
        tR = t / sqrt(evalpoly_big(ctx.U, q))           # t/R is smooth at t = 0
        M[1] += wt * 2qe * (tR - t / ω) / q
        for j in 0:d-2
            M[j+2] += wt * 2qe * q^j * tR
        end
    end
    M[1] += log(qe) / ω
    return M
end

# ---------------------------------------------------------------------------
# Power-series helpers (coefficients in ħ; any numeric type)
# ---------------------------------------------------------------------------

function series_exp(a::Vector{T}) where T      # a[1] is the ħ¹ coefficient
    M = length(a)
    h = zeros(T, M + 1)
    h[1] = one(T)
    for m in 1:M
        h[m+1] = sum(j * a[j] * h[m-j+1] for j in 1:m) / m
    end
    return h                                    # h[m+1] is the ħ^m coefficient
end

function series_div(a::Vector{T}, b::Vector{T}) where T
    c = zeros(T, length(a))
    for m in eachindex(a)
        c[m] = (a[m] - sum(c[j] * b[m-j+1] for j in 1:m-1; init=zero(T))) / b[1]
    end
    return c
end

# log(1 + Σ_{l≥1} t^l Z_l) = Σ_l t^l L_l for truncated Laurent coefficients Z_l;
# `T` is the truncation degree of the Laurent variable. Returns the L_l.
function series_log(Z::Vector{Lau}, T::Int)
    L = Lau[]
    for l in eachindex(Z)
        acc = l * Z[l]
        for k in 1:l-1
            acc -= k * trunc_above(L[k] * Z[l-k], T)
        end
        push!(L, (1 // l) * acc)
    end
    return L
end

log_constant_terms(Z::Vector{Lau}, T::Int) = Q[coef(x, 0) for x in series_log(Z, T)]

# ---------------------------------------------------------------------------
# Matching to the BW normalization and the BW norm
# ---------------------------------------------------------------------------

# N(g)/N(0) as a series in ħ = g², from the package's wavefunction coefficients.
# Gaussian moments: ∫ x^(2j) e^(-ωx²) dx = √(π/ω) (2j-1)!! / (2ω)^j.
function norm_series(pot::Potential{Q}, ν::Int, M::Int)
    A = eigenstate_coeffs(pot, ν, 2M)
    ω = pot.ω
    K = size(A, 1) - 1
    mom = zeros(Q, 2K + 1)
    mom[1] = 1
    for j in 1:K
        mom[2j+1] = mom[2j-1] * (2j - 1) / (2ω)
    end
    n = zeros(Q, M + 1)
    for m in 0:M, l in 0:2m
        a, b = view(A, :, l + 1), view(A, :, 2m - l + 1)
        for k in 0:K
            iszero(a[k+1]) && continue
            for k2 in (k % 2):2:K
                n[m+1] += a[k+1] * b[k2+1] * mom[k+k2+1]
            end
        end
    end
    return n ./ n[1], A
end

# κ(g): constant term of log(Σ_l g^l P_l(x) / x^ν) expanded at large x, as a
# series in ħ. It converts the BW normalization (coefficient of x^ν equal to 1)
# into the constant-free normalization of the WKB primitive. Zero for ν = 0.
function kappa_series(A::Matrix{Q}, ν::Int, M::Int)
    ν == 0 && return zeros(Q, M)
    T = 2 * size(A, 1)                              # truncation in y = 1/x
    Ql(l) = lau(reverse(A[:, l+1]), ν - (size(A, 1) - 1))   # P_l/x^ν in powers of y
    Q0 = Ql(0)
    inv = Q[1 / Q0.c[1]]                            # 1/Q0 as a power series in y
    for n in 1:T
        push!(inv, -sum(coef(Q0, k) * inv[n-k+1] for k in 1:n) / Q0.c[1])
    end
    invQ0 = lau(inv)
    Z = Lau[trunc_above(Ql(l) * invQ0, T) for l in 1:2M]
    κ = log_constant_terms(Z, T)
    all(iszero, κ[1:2:end]) || error("κ has odd powers of g")
    return κ[2:2:end]
end

# λ(ħ): constant term of log(σ_odd / (qR)) at q = 0, order by order in ħ.
function lambda_series(ctx::Ctx, σ::Vector{Alg}, M::Int)
    Z = Lau[serlau(ctx, shift(σ[n+1].B, -1), -σ[n+1].b // 1, 2M) for n in 1:M]
    return log_constant_terms(Z, 2M)
end

# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

reflect(pot::Potential{Q}) = Potential(Q[(-1)^(n + 1) * pot.vcoeffs[n] for n in eachindex(pot.vcoeffs)])

"""
    decay_series(pot, ν, M; nodes = 160)

Exact one-bounce width series of level ν for H = -½∂ₓ² + V(gx)/g²:

    Γ_ν(g) = Σ_exits K · g^(-2ν-1) · exp(-S/g²) · Σ_{m=0}^{M} f_m g^(2m).

Returns the energies `E` (E[m+1] = ε_{2m}) and one entry per barrier exit
(right, then left) with the exit point `qe`, the exact reduction data `I`
(`I[n+1] = (r, c)` with I_n = r + c·periods), the periods `M`, the action `S`,
the prefactor `K` and the coefficients `f`. `f` is `Vector{Rational{BigInt}}`
when no period enters beyond one loop (always for cubic and quartic
potentials), otherwise `Vector{BigFloat}`.
"""
function decay_series(pot::Potential{Q}, ν::Int, M::Int; nodes::Int=160)
    nser, A = norm_series(pot, ν, M)
    κ = kappa_series(A, ν, M)
    E = Q[]
    exits = []
    for (side, p) in ((:right, pot), (:left, reflect(pot)))
        ctx, σ, E = riccati(p, ν, M + 1)
        qe = exit_point(ctx)
        qe === nothing && continue
        λ = lambda_series(ctx, σ, M)
        I = [fp_integral(ctx, s.B, 1 // 2 - s.b) for s in σ]
        per = periods(ctx, qe; nodes)
        # One loop must be -E_0·M₋₁ exactly; higher orders have no residue.
        I[2] == (0, [-E[1]; zeros(Q, length(per) - 1)]) || error("unexpected one-loop term")
        all(iszero(I[n+1][2][1]) for n in [0; 2:M+1]) || error("residue at q = 0 beyond one loop")
        rational = all(iszero, reduce(vcat, [I[n+1][2] for n in 2:M+1]; init=Q[]))
        val(n) = rational ? I[n+1][1] : I[n+1][1] + sum(I[n+1][2] .* per)
        T = rational ? Q : BigFloat
        expo = T[2κ[m] + λ[m] - 2val(m + 1) for m in 1:M]
        f = series_div(series_exp(expo), T.(nser))
        ω = BigFloat(pot.ω)
        S = 2 * (I[1][1] + sum(I[1][2] .* per))
        K = ω^(3 // 2) * (2ω)^ν / (sqrt(BigFloat(π)) * factorial(big(ν))) *
            exp((2ν + 1) * ω * per[1])
        push!(exits, (; side, qe, I, M=per, S, K, f, λ))
    end
    return (; ν, ω=pot.ω, E, norm=nser, κ, exits)
end

"Evaluate the width series at coupling g, truncated at `order` ≤ M."
function width(d, g; order::Int=length(d.exits[1].f) - 1)
    gb = BigFloat(g)
    return sum(d.exits) do e
        F = sum(BigFloat(e.f[m+1]) * gb^(2m) for m in 0:order)
        e.K * gb^(-2d.ν - 1) * exp(-e.S / gb^2) * F
    end
end

# Γ(n + ½) for integer n ≥ 0.
gamma_half(n::Int) = factorial(big(2n)) * sqrt(BigFloat(π)) / (big(4)^n * factorial(big(n)))

"""
    large_order(d, m; order)

Large-order prediction for the BW coefficient ε_{2m} of level ν from the
width series: -(1/2π) Σ_exits K Σ_j f_j Γ(m+ν+½-j) / S^(m+ν+½-j).
"""
function large_order(d, m::Int; order::Int=length(d.exits[1].f) - 1)
    return -sum(d.exits) do e
        e.K / (2BigFloat(π)) * sum(0:order) do j
            n = m + d.ν - j
            BigFloat(e.f[j+1]) * gamma_half(n) / e.S^(n + 1 // 2)
        end
    end
end

end # module
