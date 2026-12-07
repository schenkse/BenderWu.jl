# Exact energies for rational potentials by multimodular arithmetic.
#
# The Bender-Wu recurrence runs modulo many word-size primes, and the exact
# results are recovered by the Chinese remainder theorem. The Riccati form of
# the Schrödinger equation shows that d_l·ε_l is an integer polynomial in ν for
# an explicit scale d_l, and bounds its size, so the number of primes is fixed
# in advance and the result is certified. The derivation is in
# docs/certified-energies.md; equation numbers below refer to it.

# ---------------------------------------------------------------------------
# Word-size modular arithmetic. Primes stay below 2^57, so a UInt128 holds the
# sum of 2^14 products of residues before it must be reduced.

const _PBITS = 57
# Every accumulator in `_eps_mod!` sums at most l + 1 products at order l, so
# orders up to this limit never wrap around.
const _MAX_MODULAR_ORDER = 2^14 - 2

# The solver's primes have the form p = 2^57 − c with c < 2^20, so x mod p
# follows from 2^57 ≡ c by two folds instead of a 128-bit division.
const _FOLD_LIMIT = UInt64(1) << 20

@inline function _reduce(x::UInt128, p::UInt64)
    mask = (UInt64(1) << _PBITS) - 1
    c = mask + 1 - p
    t = (x & mask) + UInt128(c) * (x >> _PBITS)               # < 2^92
    w = (t % UInt64 & mask) + c * (t >> _PBITS) % UInt64      # < 2^57 + 2^55 < 2p
    return w >= p ? w - p : w
end

@inline _mulmod(a::UInt64, b::UInt64, p::UInt64) = _reduce(widemul(a, b), p)
@inline _addmod(a::UInt64, b::UInt64, p::UInt64) = (s = a + b; s >= p ? s - p : s)
@inline _submod(a::UInt64, b::UInt64, p::UInt64) = a >= b ? a - b : a + p - b

# Modular power for any odd modulus n < 2^63, used by the primality test.
function _powmod(a::UInt64, e::Integer, n::UInt64)
    mul(x, y) = (widemul(x, y) % n) % UInt64
    r = one(UInt64)
    a %= n
    while e > 0
        isodd(e) && (r = mul(r, a))
        a = mul(a, a)
        e >>= 1
    end
    return r
end

# Inverse of a modulo p by the extended Euclidean algorithm on machine words.
function _invmod(a::UInt64, p::UInt64)
    r0, r1 = Int64(p), Int64(a % p)
    t0, t1 = Int64(0), Int64(1)
    while r1 != 0
        q = r0 ÷ r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    end
    r0 == 1 || throw(DomainError(a, "not invertible modulo $p"))
    return UInt64(mod(t0, Int64(p)))
end

_tomod(x::Integer, p::UInt64) = UInt64(mod(x, p))
_tomod(x::Rational, p::UInt64) =
    _mulmod(_tomod(numerator(x), p), _invmod(_tomod(denominator(x), p), p), p)

# Deterministic Miller-Rabin test, exact for all 64-bit integers.
function _isprime64(n::UInt64)
    n < 2 && return false
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in bases
        n % q == 0 && return n == q
    end
    d, s = n - 1, 0
    while iseven(d)
        d >>= 1
        s += 1
    end
    for a in bases
        x = _powmod(UInt64(a), d, n)
        (x == 1 || x == n - 1) && continue
        for _ in 1:s-1
            x = (widemul(x, x) % n) % UInt64
            x == n - 1 && break
        end
        x == n - 1 || return false
    end
    return true
end

# The i-th prime below 2^_PBITS, counting down. Generated lazily and shared.
const _PRIMES = UInt64[]
const _PRIMES_LOCK = ReentrantLock()

function _prime(i::Int)
    lock(_PRIMES_LOCK) do
        c = isempty(_PRIMES) ? (UInt64(1) << _PBITS) - 1 : _PRIMES[end] - 2
        while length(_PRIMES) < i
            (UInt64(1) << _PBITS) - c < _FOLD_LIMIT ||
                error("internal: ran out of primes of the form 2^$_PBITS − c with c < 2^20")
            _isprime64(c) && push!(_PRIMES, c)
            c -= 2
        end
        _PRIMES[i]
    end
end

# A prime is admissible if it divides no denominator of the coefficients and
# neither numerator nor denominator of ω. Then every division in the
# recurrence, the interpolation and the scales d_l is defined modulo p, since
# the remaining divisors (k − ν, interpolation nodes) are far below 2^56.
function _admissible(pot::Potential{Rational{BigInt}}, p::UInt64)
    ω = pot.ω
    _tomod(numerator(ω), p) != 0 && _tomod(denominator(ω), p) != 0 &&
        all(c -> _tomod(denominator(c), p) != 0, pot.vcoeffs)
end

# Admissible primes whose product exceeds 2·bound, so the symmetric residue
# modulo their product recovers any integer of absolute value ≤ bound.
function _primes_for(pot, bound::BigInt)
    ps = UInt64[]
    M = big(1)
    i = 0
    while M <= 2 * bound
        p = _prime(i += 1)
        _admissible(pot, p) || continue
        push!(ps, p)
        M *= p
    end
    return ps
end

# ---------------------------------------------------------------------------
# Certificate (Eqs. 8–13): scales d_l and a bound on ‖d_l ε_l‖.

"""
    _energy_certificate(pot, level_norm, N) -> (d, bound)

Scales `d[i]` for the orders `l = 2i ≤ N` such that `d[i] * ε_l` is an integer
polynomial in ν, and `bound ≥ ‖d[i] * ε_l‖` for every such order. The norm is
`|·|` at a fixed level `ν` when `level_norm = ν`, and the ℓ1 norm of the
coefficients in ν when `level_norm = 1`.
"""
function _energy_certificate(pot::Potential{Rational{BigInt}}, level_norm::Int, N::Int)
    vc = pot.vcoeffs
    t = 2 * pot.ω
    D = foldl(lcm, (denominator(c) for c in @view vc[2:end]); init = big(1))
    # Eq. (8): C = D·num(t)·den(t) always works; C = D suffices for t = 2.
    C = t == 2 ? D : D * numerator(t) * denominator(t)
    u(l) = l + 1 <= length(vc) ? vc[l+1] : zero(eltype(vc))
    w = [2 * u(l) * C^l * t^(l - 2) for l in 1:N]
    all(isinteger, w) || error("internal: certificate inputs are not integral")
    w = [abs(numerator(x)) for x in w]
    # Eq. (12) on grades m = 0, …, 3N/2, with Δ = N + 1 for l ≤ N, j ≤ N/2 + 1.
    Δ = N + 1
    mmax = 3 * (N ÷ 2)
    B = Vector{BigInt}(undef, mmax + 1)        # B[m+1] = B_m
    B[1] = level_norm + (N >= 1 ? w[1] : 0)
    # The convolution is symmetric, so sum half of it in place and double.
    conv, tmp = big(0), big(0)
    for m in 1:mmax
        Base.GMP.MPZ.set_si!(conv, 0)
        for g in 0:(m-2)÷2
            Base.GMP.MPZ.mul!(tmp, B[g+1], B[m-g])
            Base.GMP.MPZ.add!(conv, tmp)
        end
        Base.GMP.MPZ.mul_2exp!(conv, 1)
        if isodd(m)
            Base.GMP.MPZ.mul!(tmp, B[(m+1)÷2], B[(m+1)÷2])
            Base.GMP.MPZ.add!(conv, tmp)
        end
        B[m+1] = Δ * B[m] + conv + (m + 1 <= N ? w[m+1] : 0)
    end
    d = [2 * C^l * t^((3l - 2) ÷ 2) for l in 2:2:N]
    # Eq. (13): ‖d_l ε_l‖ ≤ B_{3l/2}, and B is nondecreasing.
    return d, B[mmax+1]
end

# ---------------------------------------------------------------------------
# Modular Bender-Wu kernel.

# Level-dependent data shared by every prime.
struct _ModPlan
    ν::Int
    N::Int
    d::Int                  # order step, see `_order_step`
    rows::Int
    cols::Int
    kmax::Vector{Int}       # kmax[l+1] = max_k(pot, ν, l)
end

function _ModPlan(pot::Potential, ν::Int, N::Int)
    rows, cols = _buffer_size(pot, ν, N)
    return _ModPlan(ν, N, _order_step(pot.vcoeffs), rows, cols,
                    [max_k(pot, ν, l) for l in 0:N])
end

# ε_l mod p for l = 0:N into `ε`, using `At` (at least cols × rows) as scratch.
# Same recurrence, loop order and skipped cells as `fill_Akl!`, with A stored
# transposed (At[l+1, k+1]) so the energy convolution reads contiguous memory.
# Sums of products accumulate in UInt128 and are reduced once per cell.
function _eps_mod!(ε::Vector{UInt64}, At::Matrix{UInt64}, pot::Potential{Rational{BigInt}},
                   P::_ModPlan, p::UInt64)
    ν, N = P.ν, P.N
    v = [_tomod(c, p) for c in pot.vcoeffs]
    v2 = [_mulmod(UInt64(2), c, p) for c in v]
    nv = length(v)
    # invd[k+1] = 1 / (2ω(k − ν)); the k = ν entry is never used.
    inv2ω = _invmod(_mulmod(UInt64(2), _tomod(pot.ω, p), p), p)
    invd = [k == ν ? zero(UInt64) : _mulmod(inv2ω, _invmod(_tomod(k - ν, p), p), p)
            for k in 0:P.rows-1]
    ε2 = zeros(UInt64, N + 1)           # 2ε_l mod p
    fill!(view(ε, 1:N+1), 0)
    fill!(view(At, 1:P.cols, 1:P.rows), 0)
    At[1, ν+1] = 1
    ε[1] = _tomod(pot.ω * (ν + big(1)//2), p)
    hν = _tomod(big(ν + 2) * (ν + 1) ÷ 2, p)
    @inbounds for l = 0:max(P.d, 1):(iszero(P.d) ? 0 : N)
        kmax = P.kmax[l+1]
        if l > 0
            # k > ν, descending; parity keeps only k + l + ν even.
            for k = kmax - isodd(kmax + l + ν):-2:ν+1
                At[l+1, k+1] = _akl_mod(At, ε2, v2, nv, invd, ν, k, l, p)
            end
            if iseven(l)
                acc = UInt128(0)
                for n = 1:min(l, nv - 1, ν - 2)
                    acc += widemul(v[n+1], At[l-n+1, ν-n-1])
                end
                e = _submod(_reduce(acc, p), _mulmod(hν, At[l+1, ν+3], p), p)
                ε[l+1] = e
                ε2[l+1] = _mulmod(UInt64(2), e, p)
            end
        end
        for k = ν - 1 - iseven(l):-2:0
            At[l+1, k+1] = _akl_mod(At, ε2, v2, nv, invd, ν, k, l, p)
        end
    end
    return ε
end

# Modular form of `_akl_update`.
@inline function _akl_mod(At, ε2, v2, nv, invd, ν, k, l, p)
    @inbounds begin
        pos = widemul(At[l+1, k+3], _mulmod(UInt64(k + 2), UInt64(k + 1), p))
        # As in `_akl_update`, the n = l term vanishes for k > ν.
        for n = 2:2:(k > ν ? l - 1 : l)
            pos += widemul(ε2[n+1], At[l-n+1, k+1])
        end
        neg = UInt128(0)
        for n = 1:min(l, nv - 1, k - 2)
            neg += widemul(v2[n+1], At[l-n+1, k-n-1])
        end
        return _mulmod(_submod(_reduce(pos, p), _reduce(neg, p), p), invd[k+1], p)
    end
end

# ---------------------------------------------------------------------------
# Drivers.

# Residues `residue!(out, scratch, p)` for every prime in `ps`, computed in
# parallel, then combined into symmetric residues modulo ∏ps by Garner's
# algorithm. `scratch()` allocates per-task workspace.
function _crt(residue!, scratch, n::Int, ps::Vector{UInt64})
    R = Matrix{UInt64}(undef, n, length(ps))
    chunks = Iterators.partition(eachindex(ps), max(1, cld(length(ps), Threads.nthreads())))
    tasks = map(chunks) do idx
        Threads.@spawn begin
            ws = scratch()
            for i in idx
                residue!(view(R, :, i), ws, ps[i])
            end
        end
    end
    foreach(wait, tasks)
    X = zeros(BigInt, n)
    M = big(1)
    for (i, p) in enumerate(ps)
        P = BigInt(p)
        Minv = invmod(mod(M, P), P)
        for j in 1:n
            X[j] += M * mod((R[j, i] - X[j]) * Minv, P)
        end
        M *= P
    end
    half = M >> 1
    return [x > half ? x - M : x for x in X]
end

# ε_l for l = 0:N of a rational potential, certified (see `energy_coeffs`).
function _energy_coeffs_exact(pot::Potential{Rational{BigInt}}, ν::Int, N::Int)
    T = Rational{BigInt}
    ε = zeros(T, N + 1)
    ε[1] = pot.ω * (ν + one(T)/2)
    N < 2 && return ε
    d, bound = _energy_certificate(pot, ν, N)
    P = _ModPlan(pot, ν, N)
    function residue!(out, ws, p)
        e = _eps_mod!(ws[1], ws[2], pot, P, p)
        for i in eachindex(d)
            out[i] = _mulmod(e[2i+1], _tomod(d[i], p), p)
        end
    end
    scratch() = (zeros(UInt64, N + 1), zeros(UInt64, P.cols, P.rows))
    X = _crt(residue!, scratch, length(d), _primes_for(pot, bound))
    for i in eachindex(d)
        ε[2i+1] = X[i] / d[i]
    end
    return ε
end

# Coefficients of the energy polynomial at even `order ≥ 2`, certified: each
# prime samples ε_order(ν) at ν = 0…n−1, interpolates, and converts to
# monomials exactly as `_epoly_sampled` does, all modulo p.
function _epoly_exact(pot::Potential{Rational{BigInt}}, order::Int)
    n = order ÷ 2 + 2
    d, bound = _energy_certificate(pot, 1, order)
    scale = d[end]
    plans = [_ModPlan(pot, ν, order) for ν in 0:n-1]
    # The buffer size is nondecreasing in ν, so the last plan's size fits all.
    scratch() = (zeros(UInt64, order + 1), zeros(UInt64, plans[end].cols, plans[end].rows),
                 zeros(UInt64, n))
    function residue!(out, ws, p)
        e, At, dd = ws
        for ν in 0:n-1
            dd[ν+1] = _eps_mod!(e, At, pot, plans[ν+1], p)[order+1]
        end
        _newton_to_monomial!(out, dd, p)
        s = _tomod(scale, p)
        for j in eachindex(out)
            out[j] = _mulmod(out[j], s, p)
        end
    end
    X = _crt(residue!, scratch, n, _primes_for(pot, bound))
    return X ./ scale
end

# Modular form of the interpolation in `_epoly_sampled`: values `dd` at
# ν = 0…n−1 (overwritten) to monomial coefficients in `c`.
function _newton_to_monomial!(c, dd, p::UInt64)
    n = length(dd)
    for k = 1:n-1
        ik = _invmod(UInt64(k), p)
        for i = n:-1:k+1
            dd[i] = _mulmod(_submod(dd[i], dd[i-1], p), ik, p)
        end
    end
    fill!(c, 0)
    c[1] = dd[n]
    len = 1
    for k = n-1:-1:1
        for j = len:-1:1
            c[j+1] = _addmod(c[j+1], c[j], p)
            c[j] = _submod(zero(UInt64), _mulmod(UInt64(k - 1), c[j], p), p)
        end
        c[1] = _addmod(c[1], dd[k], p)
        len += 1
    end
    return c
end
