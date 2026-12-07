module BenderWu

# Bender-Wu method for perturbative energy levels of polynomial potentials
# Reference: arXiv:1608.08256

export Potential, clear_cache!
export max_k, A_kl, ε_l
export initialize_Akl_eps, fill_Akl!, eigenstate_coeffs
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

Fields prefixed with an underscore are internal implementation details.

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
    _active_orders::Vector{Int}
    _order_step::Int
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
    active_orders = findall(!iszero, @view vc[2:end])
    Potential(
        vc,
        ω,
        active_orders,
        foldl(gcd, active_orders; init=0),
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
    return _max_k(pot, ν, l)
end

function _max_k(pot::Potential, ν::Int, l::Int)
    active_orders = pot._active_orders
    # Pure harmonic oscillator: no perturbation terms, all higher-order
    # corrections vanish, so Kl = ν for l=0 and 0 otherwise.
    isempty(active_orders) && return iszero(l) ? ν : 0
    L = first(active_orders)
    l < L ? (iszero(l) ? ν : 0) : ν + (L + 2) * (l ÷ L) + l % L
end

# The gcd of the active indices divides every positive order that can occur.
function _possible_order(pot::Potential, l::Int)
    d = pot._order_step
    return d > 0 && l >= first(pot._active_orders) && iszero(l % d)
end

# Wave-function degree relative to ν. Each perturbation x^(n+2) at order n
# raises the bound by n+2. The energy convolution keeps the degree of an
# earlier column, which is covered by that bound since its energy order is
# itself reachable. A negative degree marks an unreachable order.
function _relative_degrees(pot, order)
    degrees = fill(-1, order+1)
    degrees[1] = 0
    for l in 1:order
        for n in pot._active_orders
            n > l && break
            previous = degrees[l-n+1]
            previous < 0 && continue
            degrees[l+1] = max(degrees[l+1], previous+n+2)
        end
    end
    return degrees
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

# The two solvers share the derivative, potential and energy updates.
# Their convolution loops use the support information available to each path.

@inline _derivative_term(getA, k, l) = (k+2) * (k+1) * getA(k+2, l)

@inline function _akl_update(getA::FA, getε::FE, pot, ν, k, l) where {FA, FE}
    Akl = _derivative_term(getA, k, l)
    # When k > ν and l > 0, the n == l term would call ε_l(ν, l), which itself
    # depends on A(ν+2, l) — still being computed in the recursive path. The
    # term vanishes anyway since A(k, 0) = 0 for k > ν, so omitting it is both
    # correct and circular-call-safe.
    n_eps_max = (k > ν && l > 0) ? l - 1 : l
    # Energy orders must be even and divisible by the order step.
    step = lcm(2, max(1, pot._order_step))
    for n in step:step:n_eps_max
        Akl += 2 * getε(n) * getA(k, l-n)
    end
    Akl = _add_potential_terms(Akl, getA, pot._active_orders,
                               (i, n) -> -2 * pot.vcoeffs[n+1], k, l)
    return Akl / (2 * pot.ω * (k - ν))
end

@inline function _add_potential_terms(value, getA::FA, active_orders, weight::FW, k, l) where {FA, FW}
    limit = min(l, k-2)
    for (i, n) in enumerate(active_orders)
        n > limit && break
        value += weight(i, n) * getA(k-n-2, l-n)
    end
    return value
end

@inline function _eps_update(getA::FA, pot::Potential, ν::Int, l::Int) where {FA}
    ε = -(ν+2) * (ν+1) ÷ 2 * getA(ν+2, l)
    return _add_potential_terms(ε, getA, pot._active_orders, (i, n) -> pot.vcoeffs[n+1], ν, l)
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
    lock(pot._cache_lock) do
        _cached_A_kl(pot, ν, k, l)
    end
end

# Internal calls use the lock and numeric context already checked by the caller.
function _cached_A_kl(pot::Potential{T}, ν, k, l) where T
    (k < 0 || l < 0 || isodd(k+l+ν)) && return zero(T)
    k == ν && return iszero(l) ? one(T) : zero(T)
    l > 0 && !_possible_order(pot, l) && return zero(T)
    k > _max_k(pot, ν, l) && return zero(T)

    get!(pot._Akl_cache, (ν, k, l)) do
        _akl_update((kk, ll) -> _cached_A_kl(pot, ν, kk, ll),
                    n -> _cached_ε_l(pot, ν, n), pot, ν, k, l)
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
    lock(pot._cache_lock) do
        _cached_ε_l(pot, ν, l)
    end
end

function _cached_ε_l(pot::Potential{T}, ν, l) where T
    iszero(l) && return pot.ω * (ν + one(T)/2)
    (isodd(l) || !_possible_order(pot, l)) && return zero(T)

    get!(pot._εl_cache, (ν, l)) do
        _eps_update((kk, ll) -> _cached_A_kl(pot, ν, kk, ll), pot, ν, l)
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
- support: an order l can only occur if it is a sum of active perturbation
  indices n (`vcoeffs[n+1] ≠ 0`). Its wave-function degree is bounded by the
  largest sum of their powers n+2, plus ν. A pure harmonic potential only
  has l = 0.

# Note
Array indexing is 1-based: `Akl[k+1, l+1]` holds the coefficient for index k
at order l, and `ε[l+1]` holds the energy correction at order l.
"""
function fill_Akl!(Akl::AbstractMatrix, ε::AbstractVector, pot::Potential, ν::Int, maxorder::Int)
    _check_context(pot)
    # The solver indexes Akl[k+1, l+1] and ε[n+1].
    Base.require_one_based_indexing(Akl, ε)
    T = eltype(pot.vcoeffs)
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

    plan = _iterative_plan(pot, _relative_degrees(pot, maxorder))
    twice_ε = _energy_buffer(T, maxorder+1)
    return _fill_Akl!(Akl, ε, twice_ε, pot, ν, plan)
end

function _iterative_plan(pot, degrees)
    energy_orders = [l for l in 2:2:length(degrees)-1 if degrees[l+1] >= 0]
    # First order whose degree bound reaches each k-ν. Later bounds can
    # decrease for sparse potentials, so the kernel also checks each column.
    first_order = zeros(Int, maximum(degrees)+1)
    largest = 0
    for l in 1:length(degrees)-1
        bound = degrees[l+1]
        if bound > largest
            first_order[largest+2:bound+1] .= l
            largest = bound
        end
    end
    potential_factors = [-2 * pot.vcoeffs[n+1] for n in pot._active_orders]
    return (; degrees, energy_orders, first_order, potential_factors)
end

_energy_buffer(T, cols) = Vector{typeof(2 * zero(T))}(undef, cols)

@inline function _iterative_A_kl(getA::FA, twice_ε, pot, plan, denominator, ν, k, l) where {FA}
    value = _derivative_term(getA, k, l)
    limit = k > ν ? l - plan.first_order[k-ν+1] : l
    for n in plan.energy_orders
        n > limit && break
        bound = plan.degrees[l-n+1]
        (bound < 0 || k-ν > bound) && continue
        value += twice_ε[n+1] * getA(k, l-n)
    end
    value = _add_potential_terms(value, getA, pot._active_orders,
                                 (i, n) -> plan.potential_factors[i], k, l)
    return value / denominator
end

function _fill_Akl!(Akl, ε, twice_ε, pot::Potential{T}, ν, plan) where T
    # The recurrence reads entries it never writes (padding rows, the k = ν row
    # for l > 0, entries beyond each order's support) and expects them zero.
    fill!(Akl, zero(T))
    fill!(ε, zero(T))
    ω = pot.ω
    Akl[ν+1, 1] = one(ω)
    ε[1] = ω * (ν + one(T)/2)
    getA = (k, l) -> Akl[k+1, l+1]
    twice_ω = 2 * ω
    denominators = [twice_ω * delta for delta in -ν:length(plan.first_order)-1]
    for l in 0:length(plan.degrees)-1
        bound = plan.degrees[l+1]
        bound < 0 && continue
        kmax = ν + bound
        # Parity: only k with k + l + ν even are nonzero.
        if l > 0
            for k = kmax - isodd(kmax + l + ν):-2:ν+1
                Akl[k+1, l+1] =
                    _iterative_A_kl(getA, twice_ε, pot, plan, denominators[k+1], ν, k, l)
            end
            if iseven(l)
                ε[l+1] = _eps_update(getA, pot, ν, l)
                twice_ε[l+1] = 2 * ε[l+1]
            end
        end
        for k = ν - 1 - iseven(l):-2:0
            Akl[k+1, l+1] =
                _iterative_A_kl(getA, twice_ε, pot, plan, denominators[k+1], ν, k, l)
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
    find_epoly(pot, order; threaded=false)

Return the coefficients of the energy polynomial ε^(order)(ν) at perturbation
order `order`.

The energy polynomial at even order l has degree at most l/2+1 and parity
(-1)^(l/2+1) in ν+1/2. For odd parity, divide out a factor of ν+1/2. The
result can be interpolated in ν(ν+1) from about half as many integer levels
as there are coefficients. Divided differences and conversion to monomial
coefficients take O(n²) arithmetic operations and are exact for rational
potentials.

Sampling uses the iterative solver with a reused buffer and leaves the
potential's recursive caches alone. Pass `threaded=true` to sample levels
concurrently with one work buffer per worker, up to the number of Julia threads.

Returns a zero vector for odd orders and for even orders that cannot be
formed from the potential's active perturbation indices.
Throws `ArgumentError` for negative `order`.
The element type matches `eltype(pot.vcoeffs)`; see Accuracy below before
using floating-point potentials at high order.

# Accuracy
Recovering monomial coefficients becomes ill-conditioned as the order
increases, especially for potentials containing odd powers. For
`V = x²/2 + x⁴` in `Float64`, the worst relative coefficient error is about
1e-13 at order 20 and 7e-4 at order 50.

- `Rational` potentials are exact; use them when you need the coefficients.
- With `BigFloat`, set the working precision deliberately (`setprecision`).
  Check a result by comparing with a run at higher precision.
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
function find_epoly(pot::Potential{T}, order::Int; threaded::Bool=false) where T
    _check_order(order)
    _check_context(pot)
    degree = order ÷ 2 + 1
    order == 0 && return T[pot.ω * (one(T)/2), pot.ω]
    (isodd(order) || !_possible_order(pot, order)) && return zeros(T, degree+1)
    degrees = _relative_degrees(pot, order)
    last(degrees) < 0 && return zeros(T, degree+1)

    # The oscillator automorphism a ↦ i a†, a† ↦ i a sends H(g) to
    # -H(ig) and the number operator N to -N-1. Thus ε_l(-ν-1) =
    # (-1)^(l/2+1) ε_l(ν). Interpolate the even part in z = ν(ν+1).
    odd = isodd(degree)
    n = degree ÷ 2 + 1
    dd = Vector{T}(undef, n)
    half = one(T)/2
    plan = _iterative_plan(pot, degrees)
    workers = threaded ? min(n, Threads.nthreads()) : 1
    if workers == 1
        _sample_epoly!(dd, pot, plan, odd, half, 0:n-1)
    else
        @sync for worker in 1:workers
            Threads.@spawn _sample_epoly!(dd, pot, plan, odd, half, worker-1:workers:n-1)
        end
    end

    # z_i - z_(i-k) = k(2i-k+1) for zero-based nodes i.
    for k = 1:n-1, i = n:-1:k+1
        dd[i] = (dd[i] - dd[i-1]) / (k * (2i - k - 1))
    end
    # Convert directly to the ν basis by multiplying each Horner step by
    # z-z_(k-1) = ν²+ν-(k-1)k. Descending j preserves unprocessed entries.
    coeffs = zeros(T, degree+1)
    coeffs[1] = dd[n]
    len = 1
    for k = n-1:-1:1
        z = (k-1) * k
        for j = len:-1:1
            c = coeffs[j]
            coeffs[j+2] += c
            coeffs[j+1] += c
            coeffs[j] = -z * c
        end
        coeffs[1] += dd[k]
        len += 2
    end
    if odd
        for j = len:-1:1
            c = coeffs[j]
            coeffs[j+1] += c
            coeffs[j] = half * c
        end
    end
    return coeffs
end

function _sample_epoly!(dd, pot::Potential{T}, plan, odd, half, levels) where T
    # Verify that a spawned worker sees the caller's BigFloat context.
    _check_context(pot)
    cols = length(plan.degrees)
    Akl = Matrix{T}(undef, last(levels) + length(plan.first_order) + 2, cols)
    ε = Vector{T}(undef, cols)
    twice_ε = _energy_buffer(T, cols)
    for ν in levels
        _fill_Akl!(Akl, ε, twice_ε, pot, ν, plan)
        dd[ν+1] = odd ? ε[end] / (ν + half) : ε[end]
    end
    return nothing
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

end # module BenderWu
