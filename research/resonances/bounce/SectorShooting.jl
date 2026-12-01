# Independent numerical reference: eigenvalues of H = -½∂ₓ² + V(gx)/g² with
# boundary conditions in two chosen Stokes sectors (Gamow–Siegert states).
#
# The solution that decays along the ray arg x = θ is obtained by integrating
# ψ'' = 2(W - E)ψ inward from a far point with a Taylor-series stepper; inward
# integration is stable because that solution grows towards the origin. The
# eigenvalue is a zero of the Wronskian of the left and right solutions at
# x = 0. Shares no code with BounceBW.jl and uses no asymptotic width formula.
module SectorShooting

using BenderWu: Potential

export sector_eigenvalue, bw_seed

const CB = Complex{BigFloat}

# Coefficients w[n+1] of W(x) = V(gx)/g² = Σ_n w_n x^n.
function wcoeffs(pot::Potential, g)
    w = zeros(CB, length(pot.vcoeffs) + 2)
    for (n, v) in enumerate(pot.vcoeffs)
        w[n+2] = BigFloat(v) * BigFloat(g)^(n - 1)
    end
    return w
end

evalW(w, x) = foldr((c, acc) -> c + x * acc, w)

# One Taylor step of ψ'' = 2(W - E)ψ from x0 to x0 + h; returns (ψ, ψ').
function taylor_step(w::Vector{CB}, E::CB, x0::CB, h::CB, y::CB, dy::CB)
    d = length(w) - 1
    # W(x0 + s) = Σ_j ŵ_j s^j
    ŵ = [sum(w[n+1] * binomial(big(n), j) * x0^(n - j) for n in j:d) for j in 0:d]
    c = CB[y, dy]
    val, der = y + dy * h, dy
    hk = h                      # h^(k+1)
    tol = eps(BigFloat) * 2.0^-10
    small = 0
    for k in 0:5000
        s = -E * c[k+1]
        for j in 0:min(k, d)
            s += ŵ[j+1] * c[k-j+1]
        end
        push!(c, 2s / ((k + 2) * (k + 1)))
        der += (k + 2) * c[k+3] * hk
        hk *= h
        val += c[k+3] * hk
        small = abs(c[k+3] * hk) ≤ tol * (abs(val) + abs(der)) ? small + 1 : 0
        small ≥ 4 && return val, der
    end
    error("Taylor step did not converge")
end

"""
    ray_solution(w, E, θ) -> (ψ(0), ψ'(0))

Solution decaying along arg x = θ, propagated to the origin and normalized.
The start radius is chosen so that the error of the WKB starting slope is
damped below the working precision.
"""
function ray_solution(w::Vector{CB}, E::CB, θ)
    dir = cis(BigFloat(θ))
    Qf(t) = 2 * (evalW(w, dir * t) - E)
    need = precision(BigFloat) * log(2) / 2 + 30
    R, acc = BigFloat(4), 0.0
    while acc < need            # crude ∫ |Re(e^{iθ}√Q)| dt over the outer half
        R *= 1.25
        R < 1e6 || error("no decay along arg x = $(Float64(θ)): ray lies on an anti-Stokes line")
        ts = range(Float64(R) / 2, Float64(R); length=200)
        acc = sum(abs(real(ComplexF64(dir) * sqrt(ComplexF64(Qf(t))))) for t in ts) *
              Float64(R) / 400
    end
    s = sqrt(Qf(R))
    real(dir * s) > 0 || (s = -s)
    y, dy = one(CB), -s
    t = R
    while t > 0
        h = min(t, 1 / (1 + sqrt(abs(Qf(t)))))
        y, dy = taylor_step(w, E, dir * t, -dir * h, y, dy)
        nrm = sqrt(abs2(y) + abs2(dy))
        y, dy, t = y / nrm, dy / nrm, t - h
    end
    return y, dy
end

"""
    sector_eigenvalue(pot, g, θL, θR, E0; maxiter = 60)

Eigenvalue near `E0` of H = -½∂ₓ² + V(gx)/g² whose eigenfunction decays along
arg x = θL and along arg x = θR. Secant iteration on the Wronskian at x = 0 in
`Complex{BigFloat}` at the current precision, stopped when the step reaches the
rounding floor (it no longer shrinks).
"""
function sector_eigenvalue(pot::Potential, g, θL, θR, E0; maxiter::Int=60)
    w = wcoeffs(pot, g)
    function F(E)
        yl, dl = ray_solution(w, E, θL)
        yr, dr = ray_solution(w, E, θR)
        return yl * dr - dl * yr
    end
    Ea = CB(E0)
    Eb = Ea * (1 + BigFloat(2)^-30) - im * BigFloat(2)^-40
    Fa, Fb = F(Ea), F(Eb)
    last = abs(Eb - Ea)
    for _ in 1:maxiter
        Fb == Fa && return Eb
        Ec = Eb - Fb * (Eb - Ea) / (Fb - Fa)
        step = abs(Ec - Eb)
        step < sqrt(eps(BigFloat)) && step ≥ last / 2 && return Eb
        Ea, Fa, Eb, Fb, last = Eb, Fb, Ec, F(Ec), step
    end
    error("secant iteration did not converge")
end

"Optimally truncated BW sum Σ ε_l g^l (real seed for the eigenvalue search)."
function bw_seed(ε::AbstractVector, g)
    gb = BigFloat(g)
    terms = [BigFloat(ε[l+1]) * gb^l for l in 0:length(ε)-1]
    nz = [i for i in 3:2:length(terms) if !iszero(terms[i])]
    isempty(nz) && return sum(terms)
    stop = nz[argmin(abs.(terms[nz]))]
    return sum(terms[1:stop])
end

end # module
