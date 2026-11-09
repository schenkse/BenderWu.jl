# Riccati–Padé method (RPM; F. M. Fernández and coworkers) for the complex resonances of
#
#   H = -½ d²/dx² + ½ x² - g x⁴,   g > 0,   E = E_R - iΓ/2.
#
# Riccati equation. For parity s = 0 (even) or s = 1 (odd) put f(x) = s/x - ψ'(x)/ψ(x).
# The Schrödinger equation ψ'' = 2(V - E)ψ becomes (the 1/x² term cancels since s² = s)
#
#   f² - 2s f/x - f' = 2(V - E) = x² - 2g x⁴ - 2E.
#
# f is odd and regular at x = 0. Inserting f = Σ_{j≥0} f_j x^{2j+1} and matching x^{2j}:
#
#   f_0 = 2E/(2s + 1),
#   f_j = (Σ_{k=0}^{j-1} f_k f_{j-1-k} - c_j)/(2j + 2s + 1),   c_1 = 1, c_2 = -2g, else 0.
#
# f_j(E) is a real polynomial in E of degree j + 1 (check: g = 0, E = s + ½ gives f = x).
#
# Quantization condition (Fernández, Ma, Tipping, Phys. Rev. A 39, 1605 (1989)):
#
#   H_D^d(E) = det[f_{i+j+d+1}]_{i,j=0}^{D-1} = 0,    D = 1, 2, …,   d = 0, 1, …
#
# (= |f_{i+j+d-1}|_{i,j=1}^D in their 1-based notation). It is the solvability condition for
# a Padé approximant [N+d/N](z), N = D-1, z = x², that reproduces one more Taylor
# coefficient of Σ f_j z^j than a Padé approximant normally does. H_D^d is a real polynomial
# in E of degree D(D+d+1), so its complex roots come in conjugate pairs; the physical
# (outgoing-wave) resonance is the member with Im E < 0.
#
# Numerics: everything is Complex{BigFloat}. H_D^d and its logarithmic derivative
# H'/H = tr(M⁻¹ M') (Jacobi's formula, M = Hankel matrix, M' from differentiating the f_j
# recursion) come from one LU factorization. Roots are found by Newton's method,
# E ← E - H/H', and counted by the argument principle.
#
# Run:  julia --project=research/resonances research/resonances/riccati_pade.jl

using LinearAlgebra, Printf

const CBig = Complex{BigFloat}

"""
    riccati_coeffs(E, g, s, N) -> (f, df)

Taylor coefficients `f[j+1] = f_j(E)` of f(x)/x in powers of x², j = 0..N, for parity `s`,
together with their derivatives `df[j+1] = df_j/dE`.
"""
function riccati_coeffs(E::CBig, g::BigFloat, s::Int, N::Int)
    f = Vector{CBig}(undef, N + 1)
    df = Vector{CBig}(undef, N + 1)
    f[1] = 2E / (2s + 1)
    df[1] = CBig(2) / (2s + 1)
    for j in 1:N
        acc = zero(CBig)
        dacc = zero(CBig)
        for k in 0:j-1
            acc += f[k+1] * f[j-k]       # f_k f_{j-1-k}
            dacc += df[k+1] * f[j-k]     # sum is symmetric, so d/dE gives 2 Σ df_k f_{j-1-k}
        end
        c = j == 1 ? one(BigFloat) : j == 2 ? -2g : zero(BigFloat)
        f[j+1] = (acc - c) / (2j + 2s + 1)
        df[j+1] = 2dacc / (2j + 2s + 1)
    end
    return f, df
end

"""
    hankel_eval(E, g, s, D, d) -> (H, L)

RPM determinant `H = H_D^d(E)` and its logarithmic derivative `L = H'(E)/H(E)`.
"""
function hankel_eval(E::CBig, g::BigFloat, s::Int, D::Int, d::Int)
    f, df = riccati_coeffs(E, g, s, 2D + d)
    M = [f[i+j+d+2] for i in 0:D-1, j in 0:D-1]
    Mp = [df[i+j+d+2] for i in 0:D-1, j in 0:D-1]
    F = lu(M; check = false)
    H = det(F)
    L = iszero(H) ? CBig(Inf) : tr(F \ Mp)
    return H, L
end

"""
    newton(E0, g, s, D, d; maxit = 200) -> (E, iterations, last step) or nothing

Newton iteration E ← E - 1/L for a root of H_D^d, started at `E0`. Stops when the step drops
below 2^(16 - precision)·|E|, or when the steps stop shrinking for 3 iterations (round-off
floor, which near a tight cluster of roots lies well above 2^-precision); then the iterate
with the smallest step is returned, provided that step is below 2^(-precision/4)·|E|.
Otherwise (stagnation away from a root, or `maxit` steps) returns `nothing`.
"""
function newton(E0::CBig, g::BigFloat, s::Int, D::Int, d::Int; maxit::Int = 200)
    E = E0
    tol = BigFloat(2)^(16 - precision(BigFloat))
    best, bestδ, stall = E0, BigFloat(Inf), 0
    for it in 1:maxit
        _, L = hankel_eval(E, g, s, D, d)
        isfinite(L) || return E, it, zero(BigFloat)
        δ = 1 / L
        E -= δ
        abs(δ) <= tol * abs(E) && return E, it, abs(δ)
        if abs(δ) < bestδ
            best, bestδ, stall = E, abs(δ), 0
        elseif (stall += 1) >= 3
            return bestδ < sqrt(sqrt(tol / 2^16)) * abs(best) ? (best, it, bestδ) : nothing
        end
    end
    return nothing
end

"""
    winding(g, s, D, d, path) -> Int

Number of roots of H_D^d inside the closed polygon `path` (vertices, counterclockwise),
from the argument principle. Each edge is walked with steps h such that |L h| < ½ at both
ends and the phase of H changes by less than ½, so the winding cannot alias.
"""
function winding(g::BigFloat, s::Int, D::Int, d::Int, path::Vector{CBig})
    total = 0.0
    for k in eachindex(path)
        a, b = path[k], path[mod1(k + 1, length(path))]
        len = abs(b - a)
        u = (b - a) / len
        τ = zero(BigFloat)
        h = len / 8
        H0, L0 = hankel_eval(a, g, s, D, d)
        while τ < len
            h = min(h, len - τ)
            H1, L1 = hankel_eval(a + u * (τ + h), g, s, D, d)
            dφ = Float64(angle(H1) - angle(H0))
            dφ -= 2π * round(dφ / 2π)
            if abs(dφ) < 0.5 && abs(L0 * h) < 0.5 && abs(L1 * h) < 0.5
                total += dφ
                τ += h
                H0, L0 = H1, L1
                h *= 2
            else
                h /= 2
                h < len * BigFloat(2)^(-200) && error("root on contour near $(a + u * τ)")
            end
        end
    end
    n = total / 2π
    abs(n - round(n)) < 1e-3 || error("non-integer winding $n")
    return round(Int, n)
end

rect(re0, re1, im0, im1) = CBig[CBig(re0, im0), CBig(re1, im0), CBig(re1, im1), CBig(re0, im1)]

"""
    box_roots(g, s, D, d, re0, re1, im0, im1; wmin, exclude) -> Vector{Tuple{CBig, Int}}

All roots of H_D^d in the rectangle [re0, re1] × [im0, im1], by recursive subdivision with
winding counts. Isolated roots are polished by Newton and returned as (E, 1); groups of k > 1
roots inside a box narrower than `wmin` are returned as (box centre, k). Boxes lying inside
one of the disks `exclude = [(centre, radius), …]` are skipped (counted separately).
"""
function box_roots(g, s, D, d, re0, re1, im0, im1; wmin = BigFloat(1e-8), n = nothing,
                   exclude = Tuple{CBig, BigFloat}[])
    n === nothing && (n = winding(g, s, D, d, rect(re0, re1, im0, im1)))
    n == 0 && return Tuple{CBig, Int}[]
    any(all(abs(z - c) < r for z in rect(re0, re1, im0, im1)) for (c, r) in exclude) &&
        return Tuple{CBig, Int}[]
    centre = CBig((re0 + re1) / 2, (im0 + im1) / 2)
    width = max(re1 - re0, im1 - im0)
    if n == 1
        r = newton(centre, g, s, D, d)
        if r !== nothing && re0 <= real(r[1]) <= re1 && im0 <= imag(r[1]) <= im1
            return [(r[1], 1)]
        end
    end
    width < wmin && return [(centre, n)]
    # Off-centre split, so the real axis and symmetry lines never lie on a box edge.
    rm = re0 + (re1 - re0) * BigFloat(0.4871)
    imm = im0 + (im1 - im0) * BigFloat(0.5129)
    out = Tuple{CBig, Int}[]
    subs = ((re0, rm, im0, imm), (rm, re1, im0, imm), (re0, rm, imm, im1))
    left = n
    for b in subs
        nb = winding(g, s, D, d, rect(b...))
        left -= nb
        append!(out, box_roots(g, s, D, d, b...; wmin, n = nb, exclude))
    end
    append!(out, box_roots(g, s, D, d, rm, re1, imm, im1; wmin, n = left, exclude))
    return out
end

"""
    circle(c, r; n = 32) -> Vector{CBig}

Vertices of a regular n-gon of radius `r` around `c`, for `winding`.
"""
circle(c, r; n = 32) = CBig[c + r * cis(2 * big(π) * k / n) for k in 0:n-1]

# ---------------------------------------------------------------------------------------
# Driver: continuation in D, coarse scans, root census, precision study.
# Couplings are passed as Rationals and converted at the working precision of each order.

"""
    prec_bits(D, bits = 10) -> Int

Working precision 64 + bits·D at order D. Measured (section 4 of `main`): the truncation
error falls by ~1.9 decades per order; the round-off error of the root is ≈ 2^-p times a
factor growing by ~0.7 decades per order for the lowest state of each parity (ν = 0, 1),
so bits = 10 suffices, but by ~2.2 decades per order for ν = 2, which needs bits ≈ 16.
"""
prec_bits(D, bits = 10) = 64 + bits * D

"""
    follow(E0, g, s, d, Ds; bits = 10) -> Vector{CBig}

Continuation of one root of H_D^d through the orders `Ds` (increasing or decreasing): Newton
at `Ds[k]` starts from the root found at `Ds[k-1]`, at precision `prec_bits(D, bits)`.
Returns the roots found before the first Newton failure.
"""
function follow(E0, g::Rational, s::Int, d::Int, Ds; bits = 10)
    roots = CBig[]
    E = E0
    for D in Ds
        r = setprecision(BigFloat, prec_bits(D, bits)) do
            newton(CBig(E), BigFloat(g), s, D, d)
        end
        r === nothing && break
        E = r[1]
        push!(roots, E)
    end
    return roots
end

relerr(a, b) = Float64(abs(a - b) / abs(b))

"""
    digits_agree(a, b) -> Float64

Number of agreeing significant digits of two reals, -log10(|a - b|/|b|).
"""
digits_agree(a, b) = a == b ? Inf : Float64(-log10(abs(a - b) / abs(b)))

"""
    asymptotic_width(g) -> BigFloat

Leading semiclassical -Im E_0 = √(2/(πg)) e^{-1/(3g)}; used for validation only.
"""
asymptotic_width(g) = sqrt(2 / (big(π) * g)) * exp(-1 / (3g))

"""
    find_resonances(g, s, Dscan, box) -> (resonances, groups, spurious)

Coarse scan: all roots of H_Dscan^0 in `box` (re0, re1, im0, im1). Each root with Im E < 0
seeds a continuation Dscan → Dscan + 10. Sequences ending within 1e-8 (relative) of each other
form a group. A group whose best member moves by < 1e-15 between the last two orders is a
converged resonance, represented by that member's root at Dscan + 10. Returns these roots
(sorted by Re E), the group sizes, and the Dscan roots of the non-converging sequences.
"""
function find_resonances(g::Rational, s::Int, Dscan::Int, box)
    roots = setprecision(BigFloat, prec_bits(Dscan)) do
        box_roots(BigFloat(g), s, Dscan, 0, BigFloat.(box)...; wmin = BigFloat(10)^-60)
    end
    # Lower half plane; Newton-polished real roots keep |Im E| ~ 2^-p and are left out.
    tiny = BigFloat(2)^(-prec_bits(Dscan) ÷ 2)
    seqs = [follow(E, g, s, 0, Dscan:Dscan+10) for (E, k) in roots if imag(E) < -tiny * abs(E)]
    spurious = CBig[q[1] for q in seqs if length(q) < 11]
    seqs = filter(q -> length(q) == 11, seqs)
    moved(q) = relerr(q[end-1], q[end])
    groups = Vector{Vector{CBig}}[]
    for q in sort(seqs; by = moved)
        i = findfirst(G -> relerr(q[end], G[1][end]) < 1e-8, groups)
        i === nothing ? push!(groups, [q]) : push!(groups[i], q)
    end
    res, sizes = CBig[], Int[]
    for G in groups
        if moved(G[1]) < 1e-15
            push!(res, G[1][end]); push!(sizes, length(G))
        else
            append!(spurious, [q[1] for q in G])
        end
    end
    p = sortperm(real.(res))
    return res[p], sizes[p], spurious
end

"""
    census(g, s, d, D, res, box) -> (total, near, others)

Roots of H_D^d in `box`: `total` from the argument principle, `near[i]` inside the disk of
radius ρ_i = min(|Im E_i|, |E_i|/10)/2 around resonance `res[i]` (as many lie near its
conjugate), and `others`, all remaining roots as (E, multiplicity) from `box_roots`.
"""
function census(g::Rational, s::Int, d::Int, D::Int, res, box)
    setprecision(BigFloat, prec_bits(D)) do
        gb = BigFloat(g)
        total = winding(gb, s, D, d, rect(BigFloat.(box)...))
        disks = Tuple{CBig, BigFloat}[]
        near = Int[]
        for E in res
            ρ = min(abs(imag(E)), abs(E) / 10) / 2
            push!(near, winding(gb, s, D, d, circle(CBig(E), ρ)))
            push!(disks, (CBig(E), ρ), (conj(CBig(E)), ρ))
        end
        others = box_roots(gb, s, D, d, BigFloat.(box)...; n = total,
                           wmin = BigFloat(10)^-12, exclude = disks)
        filter!(((E, k),) -> all(abs(E - c) >= r for (c, r) in disks), others)
        return total, near, others
    end
end

"""
    precision_scan(g, s, d, D, Eref, ps) -> Vector{Float64}

log10 of the relative deviation from `Eref` (a root of H_D^d computed at higher precision) of
the root obtained by Newton from `Eref` at each working precision in `ps`.
"""
function precision_scan(g::Rational, s::Int, d::Int, D::Int, Eref::CBig, ps)
    map(ps) do p
        r = setprecision(BigFloat, p) do
            newton(CBig(Eref), BigFloat(g), s, D, d)
        end
        r === nothing ? NaN : log10(relerr(r[1], Eref))
    end
end

fmtg(g) = "$(numerator(g))/$(denominator(g))"
sig(x) = @sprintf("%.1f", min(x, 99.9))
mean(x) = sum(x) / length(x)

"""
    sequences(E0, g, s, top; bits = 10) -> (seq0, seq1)

RPM roots `Dict(D => E)` for d = 0 and d = 1, D = 5..top: Newton for H_10^d started at `E0`
(an estimate of the resonance), then continuation upwards to `top` and downwards to D = 5.
"""
function sequences(E0::CBig, g::Rational, s::Int, top::Int; bits = 10)
    out = Dict{Int, CBig}[]
    for d in (0, 1)
        E = follow(E0, g, s, d, 10:10; bits)[1]
        up = follow(E, g, s, d, 11:top; bits)
        down = follow(E, g, s, d, 9:-1:5; bits)
        push!(out, Dict(zip(vcat(10, 11:10+length(up), 9:-1:10-length(down)), vcat(E, up, down))))
    end
    return out[1], out[2]
end

"""
    print_sequence(io, g, ν, seq0, seq1, Dtab)

Convergence table of one resonance: roots for d = 0 and d = 1 at the orders `Dtab`, with the
number of digits of Re E and Im E agreeing with the d = 0 root at the largest order, plus
a least-squares fit of the geometric rate.
"""
function print_sequence(io, g, ν, seq0, seq1, Dtab)
    top = maximum(keys(seq0))
    Eref = seq0[top]
    @printf(io, "\ng = %s, ν = %d   reference E_ref: d = 0, D = %d\n", fmtg(g), ν, top)
    @printf(io, "  E_ref = %.55e\n          %.55e i\n", real(Eref), imag(Eref))
    @printf(io, "  %4s %2s  %-24s %-26s %7s %7s\n", "D", "d", "Re E", "Im E", "dig Re", "dig Im")
    for (d, seq) in ((0, seq0), (1, seq1)), D in Dtab
        haskey(seq, D) || continue
        E = seq[D]
        dre = digits_agree(real(E), real(Eref))
        dim = imag(E) == 0 ? 0.0 : digits_agree(imag(E), imag(Eref))
        @printf(io, "  %4d %2d  %-24s %-26s %7s %7s\n", D, d, @sprintf("%.20f", real(E)),
                @sprintf("%.18e", imag(E)), sig(dre), sig(dim))
    end
    haskey(seq0, top - 1) && @printf(io, "  |E_%d - E_%d|/|E| = %.1e (d = 0)", top, top - 1,
                                      relerr(seq0[top-1], Eref))
    haskey(seq1, top) && @printf(io, ";  d = 1 vs d = 0 at D = %d: %.1e", top, relerr(seq1[top], Eref))
    println(io)
    pts = [(D, log10(relerr(seq0[D], Eref))) for D in 8:top-10 if haskey(seq0, D)]
    if length(pts) >= 3
        x = first.(pts); y = last.(pts)
        slope = sum((x .- mean(x)) .* (y .- mean(y))) / sum((x .- mean(x)) .^ 2)
        @printf(io, "  rate: |E_D - E_ref|/|E| ≈ 10^(%.2f D), fit over D = %d..%d\n", slope, x[1], x[end])
    end
end

"""
    main(; Dmax = 80)

Reproduce the tables: (1) coarse scan and seeds, (2) convergence tables (ν = 0 up to `Dmax`,
ν = 1, 2 up to min(Dmax, 40)), (3) root census, (4) precision study, (5) small g and the
semiclassical width. Independent jobs run as tasks; start Julia with `-t N` to use N threads.
"""
function main(; Dmax = 80)
    io = stdout
    box = (0, 3, -6//5, 6//5)
    gs = (1//10, 1//20, 1//50)
    t0 = time()

    # 1. Coarse scan at D = 10 (d = 0) and seeds.
    println(io, "== 1. coarse scan: roots of H_10^0 in Re E ∈ [0, 3], Im E ∈ [-1.2, 1.2] ==")
    jobs = [(g, s) for g in gs for s in (0, 1)]
    found = fetch.([Threads.@spawn find_resonances(g, s, 10, box) for (g, s) in jobs])
    seeds = Dict{Tuple{Rational{Int}, Int}, CBig}()           # (g, ν) => d = 0 root at D = 20
    for ((g, s), (res, sizes, spur)) in zip(jobs, found)
        @printf(io, "g = %s, %s parity: %d converging groups, %d unsettled seeds\n",
                fmtg(g), s == 0 ? "even" : "odd", length(res), length(spur))
        for (k, (E, n)) in enumerate(zip(res, sizes))
            ν = 2(k - 1) + s
            seeds[(g, ν)] = E
            @printf(io, "   ν = %d: E_20 = %.12f %+.6ei; %d lower-half roots of H_10 flow to it\n",
                    ν, real(E), imag(E), n)
        end
        for E in spur
            @printf(io, "   not settled by D = 20: %.8f %+.3ei\n", real(E), imag(E))
        end
    end
    @printf(io, "(%.0f s)\n", time() - t0); flush(io)

    # 2. Convergence tables.
    println(io, "\n== 2. convergence in D: digits agreeing with E_ref ==")
    cases = [(g, ν) for g in gs for ν in 0:2 if haskey(seeds, (g, ν))]
    timed = fetch.([Threads.@spawn begin
        t = @elapsed r = sequences(seeds[(g, ν)], g, ν % 2, ν == 0 ? Dmax : min(Dmax, 40);
                                   bits = ν == 2 ? 16 : 10)
        (r, t)
    end for (g, ν) in cases])
    best = Dict{Tuple{Rational{Int}, Int}, Dict{Int, CBig}}()
    for ((g, ν), ((s0, s1), t)) in zip(cases, timed)
        print_sequence(io, g, ν, s0, s1, (5, 10, 20, 40, 80))
        @printf(io, "  wall time (d = 0 and 1): %.0f s\n", t)
        best[(g, ν)] = s0
    end
    println(io, "\nreference check, ν = 0, D = $Dmax redone at 1.5 × prec_bits(D):")
    for g in gs
        E = best[(g, 0)][Dmax]
        r = setprecision(BigFloat, 3prec_bits(Dmax) ÷ 2) do
            newton(CBig(E), BigFloat(g), 0, Dmax, 0)
        end
        @printf(io, "  g = %s: relative change %.1e\n", fmtg(g), relerr(r[1], E))
    end
    @printf(io, "(%.0f s)\n", time() - t0); flush(io)

    # 3. Root census at D = 5, 10 (d = 0). Resonances: best estimates of all found ν.
    # D = 20 takes over an hour with the argument-principle subdivision, so it is left out.
    println(io, "\n== 3. census of the roots of H_D^0 in the box ==")
    function known(g, s)
        res, _, _ = found[findfirst(==((g, s)), jobs)]
        [haskey(best, (g, 2(k-1)+s)) ? best[(g, 2(k-1)+s)][maximum(keys(best[(g, 2(k-1)+s)]))] : E
         for (k, E) in enumerate(res)]
    end
    cjobs = [(g, s, D) for g in gs for s in (0, 1) for D in (5, 10)]
    cens = fetch.([Threads.@spawn census(g, s, 0, D, known(g, s), box) for (g, s, D) in cjobs])
    for ((g, s, D), (total, near, others)) in zip(cjobs, cens)
        res = known(g, s)
        nothers = sum(last, others; init = 0)
        ok = total == 2sum(near; init = 0) + nothers
        @printf(io, "g = %s, %s, D = %2d: %3d roots in box (degree %d); near ν = %s: %s (same near conj.); %d others%s\n",
                fmtg(g), s == 0 ? "even" : "odd", D, total, D * (D + 1),
                join(s:2:2length(res)-2+s, ","), join(near, ","), nothers, ok ? "" : "  [count mismatch]")
        for (E, k) in sort(others; by = z -> (real(z[1]), imag(z[1])))
            dist = isempty(res) ? NaN : minimum(min(relerr(E, R), relerr(E, conj(R))) for R in res)
            @printf(io, "     %.10f %+.3ei%s  (rel. distance to nearest resonance %.1e)\n",
                    real(E), imag(E), k > 1 ? " ×$k" : "", dist)
        end
    end
    @printf(io, "(%.0f s)\n", time() - t0); flush(io)

    # 4. Working precision: Newton at precision p from the root of the same order.
    println(io, "\n== 4. precision: log10 |E_D(p) - E_D|/|E_D| vs truncation log10 |E_D - E_ref|/|E| ==")
    ps = (64, 128, 192, 256, 384, 512, 768)
    @printf(io, "  %-5s %2s %3s %6s |%s\n", "g", "ν", "D", "trunc", join([@sprintf("%7s", "p=$p") for p in ps]))
    pjobs = [(g, ν, D) for (g, ν) in ((1//10, 0), (1//50, 0), (1//10, 1), (1//10, 2))
             for D in (10, 20, 40, 80) if haskey(best, (g, ν)) && haskey(best[(g, ν)], D)]
    prows = fetch.([Threads.@spawn begin
        seq = best[(g, ν)]
        top = maximum(keys(seq))
        Eref = setprecision(BigFloat, 2prec_bits(D, 16)) do
            newton(CBig(seq[D]), BigFloat(g), ν % 2, D, 0)[1]
        end
        trunc = D == top ? NaN : log10(relerr(seq[D], seq[top]))
        (trunc, precision_scan(g, ν % 2, 0, D, Eref, ps))
    end for (g, ν, D) in pjobs])
    for ((g, ν, D), (trunc, errs)) in zip(pjobs, prows)
        @printf(io, "  %-5s %2d %3d %6.1f |%s\n", fmtg(g), ν, D, trunc, join([@sprintf("%7.1f", e) for e in errs]))
    end
    @printf(io, "(%.0f s)\n", time() - t0); flush(io)

    # 5. Small g: resolution of Im E_0 and the semiclassical width √(2/(πg)) e^{-1/(3g)}.
    println(io, "\n== 5. small g, ν = 0, d = 0, and the ratio -Im E_0 / (√(2/(πg)) e^{-1/(3g)}) ==")
    small = [(1//100, 10, 40)]                                # (g, Dscan, top)
    extra = fetch.([Threads.@spawn begin
        res, _, _ = find_resonances(g, 0, Dscan, (0, 1, -1//2, 1//2))
        q = follow(res[1], g, 0, 0, Dscan:top)
        Dict(zip(Dscan:Dscan+length(q)-1, q))
    end for (g, Dscan, top) in small])
    rows = [(g, best[(g, 0)][Dmax]) for g in gs]
    for ((g, Dscan, top), q) in zip(small, extra)
        Dt = maximum(keys(q))
        for D in (Dscan, Dscan + 4, Dscan + 8, Dt)
            @printf(io, "  g = %s, D = %2d: E = %.20f %+.16ei  (dig Re %s, Im %s)\n", fmtg(g), D,
                    real(q[D]), imag(q[D]), sig(digits_agree(real(q[D]), real(q[Dt]))),
                    sig(digits_agree(imag(q[D]), imag(q[Dt]))))
        end
        push!(rows, (g, q[Dt]))
    end
    @printf(io, "  %-5s %-28s %-26s %10s %9s\n", "g", "Re E_0", "-Im E_0", "ratio", "(r-1)/g")
    for (g, E) in rows
        r = setprecision(BigFloat, 256) do
            Float64(-imag(E) / asymptotic_width(BigFloat(g)))
        end
        @printf(io, "  %-5s %.24f %.20e %10.6f %9.4f\n", fmtg(g), real(E), -imag(E), r, (r - 1) / g)
    end
    @printf(io, "\ntotal wall time %.0f s on %d threads\n", time() - t0, Threads.nthreads())
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(; Dmax = isempty(ARGS) ? 80 : parse(Int, ARGS[1]))
end
