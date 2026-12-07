module BenderWu

# Bender-Wu method for perturbative energy levels of polynomial potentials
# Reference: arXiv:1608.08256

export Potential, clear_cache!
export max_k, A_kl, ε_l
export initialize_Akl_eps, fill_Akl!, eigenstate_coeffs, energy_coeffs
export find_epoly, epoly_taylor_derivatives, evaluate_epoly

"""
    Potential(vcoeffs)
    Potential(pairs)

Represents a polynomial potential with coefficients `vcoeffs`, where `vcoeffs[n]`
is the coefficient of x^(n+1). The index-to-power map is therefore offset by one:

| index     | `vcoeffs[1]` | `vcoeffs[2]` | `vcoeffs[3]` | … | `vcoeffs[n]` |
|-----------|--------------|--------------|--------------|---|--------------|
| power     | x²           | x³           | x⁴           | … | x^(n+1)      |

A second constructor accepts `power => coefficient` pairs for cases where the
positional convention is awkward — e.g. potentials with widely separated terms.
`Potential([2 => 0.5, 4 => 1.0])` is equivalent to `Potential([0.5, 0.0, 1.0])`.
Powers must be ≥ 2; duplicate powers are summed.

Carries its own memoization caches, which are GC-managed — create one instance
per potential and reuse it across calls.

Coefficients must be real and finite, and ω = √(2·vcoeffs[1]) must be finite.
The element type must be concrete: abstract eltypes such as `Real[…]` or
`Rational[…]` throw an `ArgumentError`. It is normalized on construction:

- `Integer` coefficients are promoted to `float(T)` (`Int` → `Float64`,
  `BigInt` → `BigFloat`).
- `Rational{Int64}` (and any `Rational{<:Base.BitInteger}`) coefficients are
  promoted to `Rational{BigInt}` to prevent integer overflow at higher
  perturbation orders.
- Other real types (`Float64`, `BigFloat`, `Rational{BigInt}`, …) are kept.

The constructor copies `vcoeffs`, so later changes to the caller's vector do
not affect the potential. Treat `pot.vcoeffs` as read-only: caches are keyed
on these coefficients, and in-place changes would silently invalidate every
cached value. Construct a new `Potential` for a different polynomial.

A `BigFloat` potential is bound to the precision and rounding mode active when
it was constructed: `ω`, cached values and new computations all use that
context. Calling `A_kl`, `ε_l`, `fill_Akl!` or `find_epoly` under a different
`precision(BigFloat)` or `rounding(BigFloat)` throws an `ArgumentError`. To get
more digits, construct a new `Potential` inside `setprecision(n) do … end`.
Start from exact values: `BigFloat(0.1)` carries the rounding error of the
`Float64` literal, while `BigFloat(1//10)` is correct at the working precision.

Fields prefixed with an underscore (`_Akl_cache`, `_εl_cache`, `_cache_lock`,
`_context`) are internal implementation details. They are not part of the public API and
may change without notice.

Cache access is guarded by a `ReentrantLock`, so a single `Potential` may be
shared safely across threads.

# Example
```julia
pot   = Potential([0.5, 0.0, 1.0])        # Float64, V(x) = 0.5x² + x⁴
pot   = Potential([2 => 0.5, 4 => 1.0])   # same potential via power => coeff pairs
pot_r = Potential([1//2, 0//1, 1//1])     # Rational — auto-promoted to Rational{BigInt}
epoly = find_epoly(pot, 2)
```
"""
struct Potential{T}
    vcoeffs::Vector{T}
    ω::T
    _Akl_cache::Dict{Tuple{Int,Int,Int}, T}
    _εl_cache::Dict{Tuple{Int,Int}, T}
    _cache_lock::ReentrantLock
    _context::Union{Nothing, Tuple{Int, RoundingMode}}
end

function Potential(vcoeffs::AbstractVector{T}) where T
    # The algorithm's domain is real-valued coefficients (ω = √(2·vcoeffs[1])
    # must be real). Catch non-real eltypes here so callers get a clear error
    # rather than a downstream MethodError from `>` on Complex/etc.
    T <: Real || throw(ArgumentError(
        "Potential supports real-valued coefficient types only " *
        "(Float64, BigFloat, Rational); got eltype = $T"))
    # Normalization and BigFloat context binding dispatch on the element type,
    # so an abstract eltype (e.g. `Real[...]`) would bypass both.
    isconcretetype(T) || throw(ArgumentError(
        "vcoeffs must have a concrete element type; got eltype = $T. " *
        "Convert first, e.g. float.(v) or Rational{BigInt}.(v)"))
    isempty(vcoeffs) && throw(ArgumentError("vcoeffs must be non-empty"))
    # Always copy, so the potential owns its coefficients and caller-side
    # mutation cannot desynchronize them from the caches and ω.
    S = _coeff_type(T)
    vc = collect(S, vcoeffs)
    # Catches Inf, NaN, and zero-denominator rationals such as 1//0.
    all(isfinite, vc) || throw(ArgumentError(
        "vcoeffs must be finite; got $vc"))
    # Bender-Wu requires a positive harmonic baseline ω = √(2·vcoeffs[1]).
    # vcoeffs[1] ≤ 0 either makes ω complex (negative) or zero (which would
    # cause division-by-zero in the recursion below).
    vc[1] > zero(S) || throw(ArgumentError(
        "vcoeffs[1] (coefficient of x²) must be strictly positive; got $(vc[1])"))
    ω = _compute_ω(vc[1])
    isfinite(ω) || throw(ArgumentError(
        "ω = √(2·vcoeffs[1]) is not finite: 2·vcoeffs[1] overflows $S " *
        "for vcoeffs[1] = $(vc[1])"))
    Potential(
        vc,
        ω,
        Dict{Tuple{Int,Int,Int}, S}(),
        Dict{Tuple{Int,Int}, S}(),
        ReentrantLock(),
        _numeric_context(S),
    )
end

# Element type a Potential stores for input eltype T. Integers become floats
# (ω is generally irrational); fixed-width rationals become Rational{BigInt}
# to prevent integer overflow at higher perturbation orders.
_coeff_type(::Type{T}) where {T} = T
_coeff_type(::Type{T}) where {T<:Integer} = float(T)
_coeff_type(::Type{Rational{T}}) where {T<:Base.BitInteger} = Rational{BigInt}

function Potential(pairs::AbstractVector{<:Pair{<:Integer,T}}) where T
    isempty(pairs) && throw(ArgumentError("pairs must be non-empty"))
    any(first(p) < 2 for p in pairs) &&
        throw(ArgumentError("powers must be ≥ 2 (no x⁰ or x¹ terms allowed)"))
    maxp = maximum(first, pairs)
    # Accumulate in the normalized type so duplicate powers can't overflow
    # (e.g. Rational{Int} sums happen in Rational{BigInt}).
    vc = zeros(_coeff_type(T), maxp - 1)
    for (p, c) in pairs
        vc[p - 1] += c
    end
    return Potential(vc)
end

"""
    clear_cache!(pot)

Empty the memoization caches inside `pot` and return `pot`. Useful when
sweeping over many `(ν, l)` values and you want to bound resident memory
between batches. Clearing does not rebind a `BigFloat` potential to the
current precision; construct a new `Potential` for that.
"""
function clear_cache!(pot::Potential)
    lock(pot._cache_lock) do
        empty!(pot._Akl_cache)
        empty!(pot._εl_cache)
    end
    return pot
end

# Domain checks for public queries: quantum numbers ν and orders l are nonnegative.
function _check_level(ν::Int)
    ν < 0 && throw(ArgumentError("quantum number ν must be non-negative, got $ν"))
    return nothing
end
function _check_order(l::Int)
    l < 0 && throw(ArgumentError("perturbation order must be non-negative, got $l"))
    return nothing
end

"""
    max_k(pot, ν, l)

Return the maximum k-index K_l^(ν) at perturbation order `l` for quantum number `ν`.

K_l^(ν) bounds the support of the wave function coefficients A_{k,l}^(ν): all
coefficients with k > K_l^(ν) vanish. This bound depends on the degree of the
leading perturbation term in `pot`. Throws `ArgumentError` for negative `ν` or `l`.
"""
function max_k(pot::Potential, ν::Int, l::Int)
    _check_level(ν)
    _check_order(l)
    vcoeffs = pot.vcoeffs
    L = findfirst(!iszero, @view vcoeffs[2:end])
    # Pure harmonic oscillator: no perturbation terms, all higher-order
    # corrections vanish, so Kl = ν for l=0 and 0 otherwise.
    isnothing(L) && return iszero(l) ? ν : 0
    l < L ? (iszero(l) ? ν : 0) : ν + (L + 2) * (l ÷ L) + l % L
end

# gcd of the active perturbation indices n (vcoeffs[n+1] ≠ 0, n ≥ 1). H(g) depends
# on g only through g^d, so BW orders not divisible by d vanish. 0 if harmonic.
function _order_step(vcoeffs)
    d = 0
    for n in 1:length(vcoeffs)-1
        iszero(vcoeffs[n+1]) || (d = gcd(d, n))
    end
    return d
end

function _compute_ω(v::Rational{T}) where T
    two_v = 2 * v
    n, d = numerator(two_v), denominator(two_v)
    sn, sd = isqrt(n), isqrt(d)
    sn^2 == n && sd^2 == d ||
        throw(ArgumentError("2·vcoeffs[1] = $two_v is not a perfect rational square; ω is irrational"))
    return Rational{T}(sn, sd)
end
_compute_ω(v) = sqrt(2 * v)

# Numeric context a Potential is bound to: BigFloat results depend on the
# global precision and rounding mode; other supported types have none.
_numeric_context(::Type) = nothing
_numeric_context(::Type{BigFloat}) = (precision(BigFloat), rounding(BigFloat))

# Throw if `pot` is used under a different numeric context than it was
# constructed in, so cached values and ω never mix precisions.
function _check_context(pot::Potential{T}) where T
    ctx = _numeric_context(T)
    ctx == pot._context && return nothing
    throw(ArgumentError(
        "Potential{$T} was constructed with (precision, rounding) = " *
        "$(pot._context) but is used with $ctx. Construct a new Potential " *
        "under the target precision, ideally from exact inputs."))
end

# Shared update kernels used by both the recursive (A_kl/ε_l) and iterative
# (fill_Akl!) paths. They take accessor callables so the same formula can read
# values from a cache or from a pre-filled array. The compiler specialises on
# the callable types (FA, FE), so the closures inline without dynamic dispatch.

@inline function _akl_update(getA::FA, getε::FE, vcoeffs::Vector{T}, ω::T,
                              ν::Int, k::Int, l::Int) where {FA, FE, T}
    Akl = (k+2) * (k+1) * getA(k+2, l)
    # When k > ν and l > 0, the n == l term would call ε_l(ν, l), which itself
    # depends on A(ν+2, l) — still being computed in the recursive path. The
    # term vanishes anyway since A(k, 0) = 0 for k > ν, so omitting it is both
    # correct and circular-call-safe.
    n_eps_max = (k > ν && l > 0) ? l - 1 : l
    # Odd-order energy corrections vanish identically (see `ε_l`), so only even
    # n contribute to the energy convolution.
    for n = 2:2:n_eps_max
        Akl += 2 * getε(n) * getA(k, l-n)
    end
    # vcoeffs[n+1] is the coefficient of x^(n+2); stop at the polynomial degree.
    for n = 1:min(l, length(vcoeffs)-1)
        iszero(vcoeffs[n+1]) && continue
        Akl += -2 * vcoeffs[n+1] * getA(k-n-2, l-n)
    end
    return Akl / (2 * ω * (k - ν))
end

@inline function _eps_update(getA::FA, vcoeffs::Vector{T},
                              ν::Int, l::Int) where {FA, T}
    ε = -(ν+2) * (ν+1) ÷ 2 * getA(ν+2, l)
    for n = 1:min(l, length(vcoeffs)-1)
        iszero(vcoeffs[n+1]) && continue
        ε += vcoeffs[n+1] * getA(ν-n-2, l-n)
    end
    return ε
end

"""
    A_kl(pot, ν, k, l)

Return the wave function expansion coefficient A_{k,l}^(ν).

The ν-th perturbed eigenstate is expanded as ψ_ν(x) = e^{-ω x² / 2}·∑_l g^l ∑_k
A_{k,l}^(ν) · x^k, so A_{k,l}^(ν) is the coefficient of the monomial x^k at
perturbation order `l` (see [`eigenstate_coeffs`](@ref) for the full table).
They satisfy a recursive relation coupling different orders and indices;
results are cached inside `pot`.

Throws `ArgumentError` for negative `ν`. Negative `k` and `l` are valid
boundary arguments of the recurrence.

Boundary conditions:
- Returns `zero` for k < 0, l < 0, or k > K_l^(ν)
- Returns `one` for k == ν, l == 0 (normalisation)
- Returns `zero` for k == ν, l > 0 (higher orders do not change the x^ν coefficient)
"""
function A_kl(pot::Potential{T}, ν::Int, k::Int, l::Int) where T
    _check_context(pot)
    _check_level(ν)
    # Cheap boundary cases — not worth caching
    if k < 0 || l < 0 return zero(T) end
    if k > ν && iszero(l) return zero(T) end
    if k == ν && iszero(l) return one(T) end
    if k == ν && l > 0 return zero(T) end
    if k > max_k(pot, ν, l) return zero(T) end

    lock(pot._cache_lock) do
        get!(pot._Akl_cache, (ν, k, l)) do
            _akl_update(
                (kk, ll) -> A_kl(pot, ν, kk, ll),
                n        -> ε_l(pot, ν, n),
                pot.vcoeffs, pot.ω, ν, k, l,
            )
        end
    end
end

"""
    ε_l(pot, ν, l)

Return the perturbative energy correction ε_l^(ν) for quantum number `ν` at
perturbation order `l`.

Odd orders vanish identically. Order l=0 returns the unperturbed harmonic
energy ω·(ν + 1/2), where ω = √(2·vcoeffs[1]). Results for even orders are
cached inside `pot`. Throws `ArgumentError` for negative `ν` or `l`.

# `l` is the BW recursion index, not the physical perturbation order

`ε_l` is the coefficient of `g^l` in E_ν(g) for the scaled Hamiltonian
H(g) = -½∂ₓ² + V(gx)/g², where V is the polynomial from `vcoeffs`. A monomial
`c·x^p` enters H(g) as `c·g^(p-2)·x^p`. Odd orders vanish for every potential
because g → −g together with x → −x leaves H(g) unchanged.

With a single anharmonic monomial `x^p`, set `L = p − 2`. The physical coupling
is `λ = g^L`, the k-th order in λ sits at `l = k·L`, and `ε_l = 0` unless `L`
divides `l`. For a sextic, `ε_l(pot, ν, 2) = 0` and the first nonzero
correction is at `l = 4`.

With several anharmonic monomials, a nonzero `ε_l` needs `l` to be a sum of
active indices `p − 2`, repeats allowed. In particular, the gcd of the active
indices must divide `l`. That condition is necessary but not sufficient, and
the first nonzero index alone does not decide which orders vanish. For
V = x²/2 + x⁶ + x⁸ (indices 4 and 6) the x⁸ term contributes at `l = 6`:

```julia
pot = Potential([1//2, 0//1, 0//1, 0//1, 1//1, 0//1, 1//1])
ε_l(pot, 0, 6)   # → 105//16
```

See the "Conventions" section of the README for worked examples. To get many
orders at fixed ν, [`fill_Akl!`](@ref) is much faster than calling `ε_l` per order.
"""
function ε_l(pot::Potential{T}, ν::Int, l::Int) where T
    _check_context(pot)
    _check_level(ν)
    _check_order(l)
    # Cheap boundary cases — not worth caching
    if isodd(l) return zero(T) end
    ω = pot.ω
    if iszero(l) return ω * (ν + one(T)/2) end

    lock(pot._cache_lock) do
        get!(pot._εl_cache, (ν, l)) do
            _eps_update((kk, ll) -> A_kl(pot, ν, kk, ll), pot.vcoeffs, ν, l)
        end
    end
end

# Minimum buffer size `(rows, cols)` for the iterative solver at quantum number
# `ν` up to order `l`: `Akl` needs at least `rows × cols` and `ε` at least `cols`
# entries. `max_k` is nondecreasing in `l` once floored at ν, so the size at the
# highest order covers every lower one.
function _buffer_size(pot::Potential, ν::Int, l::Int)
    _check_level(ν)
    _check_order(l)
    # max(ν, …): pure harmonic potentials have max_k = 0 for l > 0, but the
    # boundary condition still writes Akl[ν+1, 1].
    # +3: one for the 1-based offset, two for the A(k+2, l) read at k = K_l.
    return max(ν, max_k(pot, ν, l)) + 3, l + 1
end

"""
    initialize_Akl_eps(pot, ν, l)

Allocate and return zero-initialised arrays `(Akl, ε)` sized for the iterative
computation up to perturbation order `l` for quantum number `ν`.

`Akl` has dimensions `(max(ν, K_l^(ν)) + 3) × (l + 1)` and `ε` has length
`l + 1`. Element type matches `eltype(pot.vcoeffs)`. Pass these arrays to
`fill_Akl!`; any arrays at least this large work too. Throws `ArgumentError`
for negative `ν` or `l`.
"""
function initialize_Akl_eps(pot::Potential, ν::Int, l::Int)
    rows, cols = _buffer_size(pot, ν, l)
    T = eltype(pot.vcoeffs)
    return zeros(T, rows, cols), zeros(T, cols)
end

"""
    fill_Akl!(Akl, ε, pot, ν, maxorder)

Fill pre-allocated arrays `Akl` and `ε` in-place with wave function coefficients
and energy corrections up to perturbation order `maxorder` for quantum number `ν`.

This is a non-recursive, type-stable alternative to the cached `A_kl`/`ε_l`
functions. Each order `l` is computed in three steps:

1. Compute `Akl[k, l]` for k > ν (descending from K_l^(ν))
2. Compute `ε[l]` from the boundary condition at k = ν
3. Compute `Akl[k, l]` for k < ν (descending from ν−1)

Use `initialize_Akl_eps` to allocate arrays of the correct size. Buffers may
be reused across levels, potentials and orders as long as they are at least as
large as what `initialize_Akl_eps(pot, ν, maxorder)` allocates: both arrays are
zeroed before filling, so the result matches a fresh allocation exactly.
`Akl` must be a matrix and `ε` a vector, both with one-based indexing. Both
must have element type `eltype(pot.vcoeffs)` and must not share storage
(e.g. `ε = view(Akl, 1, :)`).

Throws `ArgumentError` for negative `ν` or `maxorder`, non-one-based axes, a
mismatched element type or overlapping buffers, and `DimensionMismatch` for
undersized buffers, all before writing anything.

Cells that vanish identically are skipped and left zero:

- parity: A_{k,l} = 0 unless k + l + ν is even, and ε_l = 0 for odd l;
- order step: with d the gcd of the active perturbation indices n
  (`vcoeffs[n+1] ≠ 0`), orders l not divisible by d vanish. A pure harmonic
  potential only has l = 0.

# Note
Array indexing is 1-based: `Akl[k+1, l+1]` holds the coefficient for index k
at order l, and `ε[l+1]` holds the energy correction at order l.
"""
function fill_Akl!(Akl::AbstractMatrix, ε::AbstractVector, pot::Potential, ν::Int, maxorder::Int)
    _check_context(pot)
    # The solver indexes Akl[k+1, l+1] and ε[n+1].
    Base.require_one_based_indexing(Akl, ε)
    vcoeffs = pot.vcoeffs
    ω = pot.ω
    T = eltype(vcoeffs)
    rows, cols = _buffer_size(pot, ν, maxorder)
    (size(Akl, 1) < rows || size(Akl, 2) < cols) &&
        throw(DimensionMismatch("Akl must be at least $rows×$cols, got $(join(size(Akl), '×'))"))
    length(ε) < cols &&
        throw(DimensionMismatch("ε must have length at least $cols, got $(length(ε))"))
    (eltype(Akl) === T && eltype(ε) === T) ||
        throw(ArgumentError("Akl and ε must have element type $T, got $(eltype(Akl)) and $(eltype(ε))"))
    # The recurrence reads ε while writing Akl (and vice versa), so shared
    # storage would silently corrupt its inputs.
    Base.mightalias(Akl, ε) &&
        throw(ArgumentError("Akl and ε must not share storage"))
    # The recurrence reads entries it never writes (padding rows, the k = ν row
    # for l > 0, entries beyond each order's support) and expects them zero.
    fill!(Akl, zero(T))
    fill!(ε, zero(T))
    Akl[ν+1, 1] = one(ω)
    ε[1] = ω * (ν + one(T)/2)
    # Accessors give _akl_update / _eps_update read-only views of Akl/ε that
    # match the boundary semantics of the recursive path (k < 0 ⇒ zero).
    # Array indexing is 1-based: A(k, l) lives at Akl[k+1, l+1], ε(n) at ε[n+1].
    getA = (k, l) -> k < 0 ? zero(T) : Akl[k+1, l+1]
    getε = n -> ε[n+1]
    # Only orders divisible by the order step d contribute; harmonic (d = 0) has l = 0 only.
    d = _order_step(vcoeffs)
    for l = 0:max(d, 1):(iszero(d) ? 0 : maxorder)
        kmax = max_k(pot, ν, l)
        # Parity: only k with k + l + ν even are nonzero.
        if l > 0
            for k = kmax - isodd(kmax + l + ν):-2:ν+1
                Akl[k+1, l+1] = _akl_update(getA, getε, vcoeffs, ω, ν, k, l)
            end
            iseven(l) && (ε[l+1] = _eps_update(getA, vcoeffs, ν, l))
        end
        for k = ν - 1 - iseven(l):-2:0
            Akl[k+1, l+1] = _akl_update(getA, getε, vcoeffs, ω, ν, k, l)
        end
    end
    nothing
end

"""
    eigenstate_coeffs(pot, ν, l)

Return the 2D array of wave function expansion coefficients A_{k,l}^(ν) up to
BW recursion order `l` for quantum number `ν`.

The ν-th perturbed eigenstate is expanded as ψ_ν(x) = e^{-ω x² / 2}·∑_l g^l ∑_k
A_{k,l}^(ν) · x^k (g is the coupling of H(g), see [`ε_l`](@ref)). This function
returns the full coefficient table A_{k,l}^(ν), packed into a single 2D array
indexed as `Akl[k+1, l+1]`
(1-based offset matches [`fill_Akl!`](@ref)). The k=ν entry of the zeroth-order
column is fixed by normalisation (`Akl[ν+1, 1] == one(T)`); other entries in
that column encode the Hermite-like polynomial of the unperturbed eigenstate
and are generally non-zero for ν ≥ 2.

This is a convenience wrapper around [`initialize_Akl_eps`](@ref) followed by
[`fill_Akl!`](@ref) for callers who want only the eigenstate coefficients and
not the energy-correction array. Element type matches `eltype(pot.vcoeffs)`.

# `l` is the BW recursion index
See the [`ε_l`](@ref) docstring for the relation between `l` and the physical
perturbation order (single-monomial case: `l = k·L`).

# Example
```julia
pot = Potential([0.5, 0.0, 1.0])      # V = x²/2 + x⁴
Akl = eigenstate_coeffs(pot, 0, 4)    # ground state, up to BW order 4
Akl[1, 1] == 1.0                       # unperturbed ground state coefficient
```
"""
function eigenstate_coeffs(pot::Potential, ν::Int, l::Int)
    Akl, ε = initialize_Akl_eps(pot, ν, l)
    fill_Akl!(Akl, ε, pot, ν, l)
    return Akl
end

"""
    energy_coeffs(pot, ν, N)

Return the energy corrections ε_l^(ν) for l = 0…N as a vector, with order `l`
in entry `l+1`. Equal to the `ε` that [`fill_Akl!`](@ref) fills, without the
wave-function table.

For rational potentials the result is exact and much faster than `fill_Akl!`:
the recurrence runs modulo word-size primes, in parallel on all Julia threads,
and the exact rationals are recovered by the Chinese remainder theorem. The
number of primes follows from a proven bound on the size of the result, so no
step is probabilistic. The derivation is in `docs/certified-energies.md`.

Throws `ArgumentError` for negative `ν` or `N`.

# Example
```julia
pot = Potential([1//2, 1//1, 1//1])   # V = x²/2 + x³ + x⁴
ε = energy_coeffs(pot, 0, 150)       # exact, ε[l+1] holds order l
```
"""
function energy_coeffs(pot::Potential, ν::Int, N::Int)
    _check_context(pot)
    _check_level(ν)
    _check_order(N)
    return _energy_coeffs(pot, ν, N)
end

function _energy_coeffs(pot::Potential, ν::Int, N::Int)
    Akl, ε = initialize_Akl_eps(pot, ν, N)
    fill_Akl!(Akl, ε, pot, ν, N)
    return ε
end
_energy_coeffs(pot::Potential{Rational{BigInt}}, ν::Int, N::Int) =
    N <= _MAX_MODULAR_ORDER ? _energy_coeffs_exact(pot, ν, N) :
        invoke(_energy_coeffs, Tuple{Potential, Int, Int}, pot, ν, N)

"""
    find_epoly(pot, order)

Return the coefficients of the energy polynomial ε^(order)(ν) at perturbation
order `order`.

The energy eigenvalue at perturbation order `order` is a polynomial in the
quantum number ν. This function evaluates ε_l^(ν) at `order/2 + 2` integer
values of ν, computes divided differences (the Newton form), and converts to
the monomial basis. Compared to a Vandermonde solve this is O(n²) instead of
O(n³), and exact in rational arithmetic.

The samples come from [`fill_Akl!`](@ref) with one reused buffer, so they equal
[`ε_l`](@ref) exactly but do not fill the potential's `ε_l`/`A_kl` caches.
For rational potentials the samples, the interpolation and the conversion run
modulo many primes in parallel, and the exact coefficients are recovered with a
certified bound; see [`energy_coeffs`](@ref).

Returns a zero vector for odd `order` (all odd-order corrections vanish).
Throws `ArgumentError` for negative `order`.
The element type matches `eltype(pot.vcoeffs)`; see Accuracy below before
using floating-point potentials at high order.

# Accuracy
Recovering monomial coefficients from samples at ν = 0…n−1 is
ill-conditioned: low coefficients barely affect the large-ν samples. In
floating point the coefficients lose accuracy quickly with order. For
`V = x²/2 + x⁴` in `Float64`, the worst coefficient relative error is about
1e-12 at order 10, 5e-6 at order 20, and above 1 at order 30. The polynomial's
values suffer too, even at the sampled levels ν = 0…order/2+1: at order 50 the
relative error is 6e-4 at ν = 5. Beyond the sampled levels it extrapolates
poorly, with a relative error of about 0.9 at ν = 50.

- `Rational` potentials are exact; use them when you need the coefficients.
- With `BigFloat`, set the working precision deliberately (`setprecision`).
  The bits needed grow with order and depend on the potential: at order 50,
  roughly 160 for `x²/2 + x⁴` and 320 for `x²/2 + x³ + x⁴`. Check a result
  by comparing with a run at higher precision.
- Use `Float64` only at low orders.

A `BigFloat` potential is bound to its construction precision and rounding
mode, at every `order`. After changing either, build a new `Potential` inside
the target context. Calling [`clear_cache!`](@ref) does not change this binding.

# Example
```julia
pot   = Potential([0.5, 0.0, 1.0])
epoly = find_epoly(pot, 2)          # first correction for quartic oscillator
evaluate_epoly(3, epoly)            # energy correction at ν = 3
```
"""
function find_epoly(pot::Potential, order::Int)
    _check_order(order)
    _check_context(pot)
    if isodd(order)
        # Size matches the even-order layout (order ÷ 2 + 2) so callers can
        # index uniformly across orders; entries are zero since odd-order
        # corrections vanish identically.
        return zeros(eltype(pot.vcoeffs), order ÷ 2 + 2)
    end
    return _find_epoly(pot, order)
end

_find_epoly(pot::Potential, order::Int) = _epoly_sampled(pot, order)
_find_epoly(pot::Potential{Rational{BigInt}}, order::Int) =
    2 <= order <= _MAX_MODULAR_ORDER ? _epoly_exact(pot, order) : _epoly_sampled(pot, order)

# Energy polynomial at even `order` from samples of the iterative solver.
function _epoly_sampled(pot::Potential, order::Int)
    T = eltype(pot.vcoeffs)
    n = order ÷ 2 + 2
    # Sample ε_order(ν) at ν = 0…n−1. The buffer size is nondecreasing in ν, so
    # one sized for ν = n−1 serves every level; fill_Akl! zeroes it each time.
    Akl, ε = initialize_Akl_eps(pot, n - 1, order)
    dd = similar(ε, n)
    for ν = 0:n-1
        fill_Akl!(Akl, ε, pot, ν, order)
        dd[ν+1] = ε[order+1]
    end
    # In-place divided differences for unit-spaced nodes 0..n-1: divide by k.
    for k = 1:n-1, i = n:-1:k+1
        dd[i] = (dd[i] - dd[i-1]) / k
    end
    # Convert Newton form ∑ dd[k+1] · x(x-1)…(x-k+1) to monomial coefficients.
    # In-place Horner-like update: walking j from len downward writes
    # coeffs[j+1] += coeffs[j] using still-fresh coeffs[j], then overwrites
    # coeffs[j] = -(k-1)*coeffs[j]. The next step (smaller j) supplies the
    # additive term for the now-overwritten coeffs[j].
    coeffs = zeros(T, n)
    coeffs[1] = dd[n]
    len = 1
    for k = n-1:-1:1
        for j = len:-1:1
            coeffs[j+1] += coeffs[j]
            coeffs[j]    = -(k-1) * coeffs[j]
        end
        coeffs[1] += dd[k]
        len += 1
    end
    return coeffs
end

# Before v1.2 the order came first. Keep that form working until the next major release.
@deprecate find_epoly(order::Int, pot::Potential) find_epoly(pot, order)

"""
    epoly_taylor_derivatives(epoly)

Return the derivatives of the energy polynomial `epoly` evaluated at ν = 0.

Given `epoly = [c_0, c_1, …, c_n]` representing the polynomial ∑ c_k · ν^k,
the k-th output element (1-indexed) is k! · c_k, i.e. the k-th derivative of
the polynomial at ν = 0. Output length is `length(epoly) - 1` (the constant
term c_0 is not a derivative).
"""
function epoly_taylor_derivatives(epoly)
    isempty(epoly) && throw(ArgumentError("epoly must be non-empty"))
    T = typeof(epoly[1])
    ds = Array{T}(undef, length(epoly)-1)
    for k in 1:length(epoly)-1
        # factorial(20) fits in Int64 but factorial(21) overflows — switch to
        # BigInt at the threshold to avoid OverflowError while keeping the
        # cheap path for typical (small-order) inputs.
        fact_k = k < 20 ? factorial(k) : factorial(big(k))
        ds[k] = fact_k * epoly[k+1]
    end
    return ds
end

"""
    evaluate_epoly(n, epoly)

Evaluate the energy polynomial `epoly` at `n`.

`epoly` is a coefficient vector [c_0, c_1, ..., c_m], lowest power first,
representing ∑_k c_k · n^k. `n` may be any number, e.g. a non-integer level
such as `1//2`.
"""
function evaluate_epoly(n::Number, epoly)
    isempty(epoly) && throw(ArgumentError("epoly must be non-empty"))
    return evalpoly(n, epoly)
end

include("exact.jl")

end # module BenderWu
