# Resonance energies from fixed-coupling Bender–Wu (Taylor) recursions.
#
# H = -½ d²/dx² + V(x), with V given by a BenderWu `Potential` (vcoeffs[n] is the
# coefficient of x^(n+1)). Write
#
#     ψ(x) = exp(-b x²/2) · u(x),   u(x) = Σ_k a_k x^k,   b = β·ω,
#
# with a complex Gaussian parameter β (ω = √(2·vcoeffs[1])). The Schrödinger
# equation becomes u'' - 2b x u' + (2E - b) u + (b² x² - 2V(x)) u = 0, i.e.
#
#     (k+2)(k+1) a_{k+2} = (2b k + b - 2E) a_k - Σ_{n≥2} w_n a_{k-n},
#     w(x) = b² x² - 2V(x) = Σ_n w_n x^n.
#
# For β = 1 and V = x²/2 - g x⁴ this is the recursion
# (k+2)(k+1) a_{k+2} = (2k+1-2E) a_k - 2g a_{k-4}.
#
# Quantization conditions (all return value and E-derivative for Newton):
#   termination  a_N(E) = 0                 (parity states; "Hill determinant")
#   casoratian   a_N⁰a_{N+1}¹ - a_{N+1}⁰a_N¹ = 0   (no parity)
#   dirichlet    ψ(x_j) = 0 at finite complex points x_j
#   robin        ψ'/ψ = y_out(x_R) with the asymptotic Riccati series y_out
# See report.md for the analysis of when each converges to resonances.
module Resonances

using BenderWu: Potential, initialize_Akl_eps, fill_Akl!

export series_coeffs, termination, casoratian, dirichlet, robin
export newton, bw_seed, resonance, track

const CBig = Complex{BigFloat}

# Coefficients of w(x) = b² x² - 2V(x) as w[n] for x^n, n = 1:deg (w[1] = 0).
function _wcoeffs(pot::Potential, b)
    v = pot.vcoeffs                     # v[n] multiplies x^(n+1)
    deg = length(v) + 1
    w = zeros(typeof(b), deg)
    for n in 2:deg
        w[n] = -2 * v[n-1]
    end
    w[2] += b^2
    return w
end

"""
    series_coeffs(pot, E, N; β = 1, init = (1, 0))

Taylor coefficients `a[k+1] = a_k` (k = 0:N) of u(x) = exp(b x²/2) ψ(x), b = β·ω,
for the solution with u(0) = init[1], u'(0) = init[2], together with their
derivatives `da` with respect to E. Arithmetic follows `typeof(E)`.
"""
function series_coeffs(pot::Potential, E::Number, N::Int; β = 1, init = (1, 0))
    T = typeof(E * β)
    b = T(β) * T(pot.ω)
    w = _wcoeffs(pot, b)
    deg = length(w)
    a  = zeros(T, N + 1)
    da = zeros(T, N + 1)
    a[1] = init[1]
    N ≥ 1 && (a[2] = init[2])
    for k in 0:N-2
        c = 2b * k + b - 2E
        s, ds = c * a[k+1], c * da[k+1] - 2a[k+1]
        for n in 2:min(deg, k)
            iszero(w[n]) && continue
            s  -= w[n] * a[k-n+1]
            ds -= w[n] * da[k-n+1]
        end
        den = (k + 2) * (k + 1)
        a[k+3], da[k+3] = s / den, ds / den
    end
    return a, da
end

"""
    termination(pot, E; N, β, parity = :even)

Asymptotic termination condition a_N(E) = 0 for a parity eigenstate of an even
potential (N is rounded to the parity of the state). Equivalent to the N×N
truncated Hill determinant. Returns `(a_N, ∂a_N/∂E)`.
"""
function termination(pot::Potential, E; N::Int, β, parity::Symbol = :even)
    init = parity === :even ? (1, 0) : (0, 1)
    N += isodd(N) == (parity === :even)      # even states: even N; odd: odd N
    a, da = series_coeffs(pot, E, N; β, init)
    return a[N+1], da[N+1]
end

"""
    casoratian(pot, E; N, β)

Two-solution termination condition for potentials without parity: the 2×2
determinant of (a_N, a_{N+1}) over the fundamental solutions u(0)=1,u'(0)=0
and u(0)=0,u'(0)=1. Returns value and E-derivative.
"""
function casoratian(pot::Potential, E; N::Int, β)
    a0, d0 = series_coeffs(pot, E, N + 1; β, init = (1, 0))
    a1, d1 = series_coeffs(pot, E, N + 1; β, init = (0, 1))
    i, j = N + 1, N + 2
    D  = a0[i] * a1[j] - a0[j] * a1[i]
    dD = d0[i] * a1[j] + a0[i] * d1[j] - d0[j] * a1[i] - a0[j] * d1[i]
    return D, dD
end

# Horner evaluation of Σ c_k x^k and Σ k c_k x^(k-1).
function _horner(c, x)
    p = zero(eltype(c)) * x
    q = zero(p)
    for k in length(c):-1:1
        q = q * x + p
        p = p * x + c[k]
    end
    return p, q
end

"""
    dirichlet(pot, E; points, N, β = 1, parity = nothing)

Finite-radius Dirichlet condition ψ(x) = 0 at the given complex points, with ψ
from the Taylor series truncated at order N. With `parity` (:even/:odd) a single
point suffices; otherwise pass two points (one per escape direction) and the
2×2 determinant over the fundamental solutions is returned.
"""
function dirichlet(pot::Potential, E; points, N::Int, β = 1, parity = nothing)
    if parity !== nothing
        init = parity === :even ? (1, 0) : (0, 1)
        a, da = series_coeffs(pot, E, N; β, init)
        x = points[1]
        return first(_horner(a, x)), first(_horner(da, x))
    end
    a0, d0 = series_coeffs(pot, E, N; β, init = (1, 0))
    a1, d1 = series_coeffs(pot, E, N; β, init = (0, 1))
    xl, xr = points
    u0l, u0r, u1l, u1r = (first(_horner(c, x)) for (c, x) in
                          ((a0, xl), (a0, xr), (a1, xl), (a1, xr)))
    v0l, v0r, v1l, v1r = (first(_horner(c, x)) for (c, x) in
                          ((d0, xl), (d0, xr), (d1, xl), (d1, xr)))
    D  = u0l * u1r - u0r * u1l
    dD = v0l * u1r + u0l * v1r - v0r * u1l - u0r * v1l
    return D, dD
end

"""
    riccati_out(pot, E, M)

Coefficients c_0..c_M of the large-x asymptotic expansion y(x) = Σ_m c_m x^(p-m),
p = deg/2, of the logarithmic derivative y = ψ'/ψ of the outgoing solution for an
even-degree potential with negative leading coefficient (c_0 = +i√(2|v_deg|)).
Also returns ∂c_m/∂E. The series is asymptotic (divergent).
"""
function riccati_out(pot::Potential, E, M::Int)
    T = typeof(E)
    v = pot.vcoeffs
    deg = length(v) + 1
    iseven(deg) && v[end] < 0 || throw(ArgumentError(
        "riccati_out needs an even-degree potential with negative leading coefficient"))
    p = deg ÷ 2
    # Q(x) = 2(V - E) = Σ_n q_n x^n; y² + y' = Q. Power x^(2p-n) collects
    # Σ_{i+j=n} c_i c_j + (p-n+1) c_{n-p-1}.
    q(n) = n == 0 ? -2E : (n == 1 ? zero(T) : 2 * T(v[n-1]))
    dq(n) = n == 0 ? T(-2) : zero(T)
    c, dc = zeros(T, M + 1), zeros(T, M + 1)
    c[1] = im * sqrt(T(-2 * v[end]))
    for n in 1:M
        s, ds = zero(T), zero(T)
        pw = 2p - n                        # power of x being matched
        if pw ≥ 0
            s, ds = q(pw), dq(pw)
        end
        for i in 1:n-1
            s  -= c[i+1] * c[n-i+1]
            ds -= 2 * dc[i+1] * c[n-i+1]
        end
        m = n - p - 1                      # y' term: (p-m) c_m x^(p-m-1)
        if m ≥ 0
            s  -= (p - m) * c[m+1]
            ds -= (p - m) * dc[m+1]
        end
        c[n+1], dc[n+1] = s / (2c[1]), ds / (2c[1])
    end
    return c, dc, p
end

"""
    robin(pot, E; x, N, M, β = 1, parity = :even)

Asymptotic Robin condition ψ'(x) = y_out(x) ψ(x) at one complex point `x` on the
outgoing ray, with y_out the Riccati series truncated after M terms. Only for
parity states of even-degree potentials with negative leading coefficient.
"""
function robin(pot::Potential, E; x, N::Int, M::Int, β = 1, parity::Symbol = :even)
    init = parity === :even ? (1, 0) : (0, 1)
    a, da = series_coeffs(pot, E, N; β, init)
    b = typeof(E)(β) * pot.ω
    u, up = _horner(a, x)
    du, dup = _horner(da, x)
    c, dc, p = riccati_out(pot, E, M)
    y  = sum(c[m+1] * x^(p - m) for m in 0:M)
    dy = sum(dc[m+1] * x^(p - m) for m in 0:M)
    # ψ'/ψ = u'/u - b x  ⇒  F = u' - (y + b x) u
    F  = up - (y + b * x) * u
    dF = dup - dy * u - (y + b * x) * du
    return F, dF
end

"""
    newton(f, E0; tol, maxiter = 100)

Newton iteration for a quantization condition `f(E) -> (value, derivative)`.
Stops when the step drops below `tol` (default: 2^-(precision-16)) or stops
decreasing. Returns `(E, converged::Bool, iterations)`.
"""
function newton(f, E0; tol = nothing, maxiter::Int = 100)
    E = CBig(E0)
    tol = something(tol, ldexp(one(BigFloat), 16 - precision(BigFloat)))
    last = BigFloat(Inf)
    for it in 1:maxiter
        F, dF = f(E)
        step = F / dF
        isfinite(step) || return E, false, it
        E -= step
        s = abs(step)
        s ≤ tol * max(1, abs(E)) && return E, true, it
        # Quadratic convergence stalled at the rounding floor.
        it > 8 && s > last && s < sqrt(tol) && return E, true, it
        last = s
    end
    return E, false, maxiter
end

"""
    bw_seed(pot, ν; maxorder = 60)

Optimally truncated Rayleigh–Schrödinger series Σ_l ε_l(pot, ν, l) evaluated at
the physical potential (coupling 1 in the BenderWu scaling convention), using
the existing BenderWu iterative solver. Used only as a starting guess.
"""
function bw_seed(pot::Potential, ν::Int; maxorder::Int = 60)
    Akl, ε = initialize_Akl_eps(pot, ν, maxorder)
    fill_Akl!(Akl, ε, pot, ν, maxorder)
    s = BigFloat(ε[1])
    best = BigFloat(Inf)
    for l in 2:maxorder
        t = BigFloat(ε[l+1])
        iszero(t) && continue
        abs(t) > best && break               # optimal truncation
        best = abs(t)
        s += t
    end
    return CBig(s)
end

"""
    resonance(pot, ν; N = 400, β = cis(-π/3), method = :termination, E0)

Convenience wrapper: Newton iteration on the termination condition (parity
states of even potentials) or the Casoratian (`method = :casoratian`), started
from the optimally truncated BW series. Works at the current BigFloat precision.
"""
function resonance(pot::Potential, ν::Int; N::Int = 400, β = cis(-big(π) / 3),
                   method::Symbol = :termination, E0 = bw_seed(pot, ν))
    f = if method === :termination
        E -> termination(pot, E; N, β, parity = iseven(ν) ? :even : :odd)
    elseif method === :casoratian
        E -> casoratian(pot, E; N, β)
    else
        throw(ArgumentError("unknown method $method"))
    end
    return newton(f, E0)
end

"""
    track(make_pot, gs, ν; kw...)

Follow the ν-th resonance along the coupling values `gs` (increasing), seeding
the first point with the BW series and later points by linear extrapolation of
the previous roots. `make_pot(g)` returns the `Potential`; keyword arguments
are passed to [`resonance`](@ref). Returns the vector of roots.
"""
function track(make_pot, gs, ν::Int; kw...)
    roots = CBig[]
    for (i, g) in enumerate(gs)
        pot = make_pot(g)
        E0 = i == 1 ? bw_seed(pot, ν) :
             i == 2 ? roots[1] : 2roots[end] - roots[end-1]
        E, ok, _ = resonance(pot, ν; E0, kw...)
        ok || @warn "Newton did not converge" g ν
        push!(roots, E)
    end
    return roots
end

end # module
