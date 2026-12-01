# Experimental leading-exponential quartic width series. The normalized
# connection formula and Dunne-Unsal identity are SUPPLIED inputs, not derived
# by this module. All coefficient arithmetic is exact. No production API change.
module WidthReconstruction

using BenderWu
export quartic_fluctuations, leading_width, energy_coefficients, ratio_extraction

const Rat = Rational{BigInt}

"Evaluate a polynomial derivative at integer ν; ∂B = ∂ν since B = ν + 1/2."
function derivative_at(c, ν)
    result = zero(eltype(c))
    for j in length(c):-1:2
        result = result * ν + (j - 1) * c[j]
    end
    return result
end

"Exact coefficients f₀…f_M from BW energy polynomials through physical order M+1."
function quartic_fluctuations(M::Int; ν::Int=0)
    M ≥ 0 || throw(ArgumentError("M must be nonnegative"))
    ν ≥ 0 || throw(ArgumentError("ν must be nonnegative"))
    pot = Potential([1//2, 0//1, -1//1])
    ep = Rat[1; [derivative_at(find_epoly(2m, pot), ν) for m in 1:M+1]]
    # A = 1/(3g) + Σ a_m g^m, with its g-independent part fixed externally.
    a = Rat[-ep[m+2] / (3m) for m in 1:M]
    h = zeros(Rat, M + 1)
    h[1] = 1
    for m in 1:M
        h[m+1] = -sum(j * a[j] * h[m-j+1] for j in 1:m) / m
    end
    f = Rat[sum(ep[j+1] * h[m-j+1] for j in 0:m) for m in 0:M]
    return (; f, a, h, ep)
end

"Evaluate the supplied normalized one-exponential width; M is an explicit truncation."
function leading_width(g, f; ν::Int=0, M::Int=length(f)-1)
    g > 0 || throw(ArgumentError("g must be positive"))
    0 ≤ M < length(f) || throw(ArgumentError("M outside coefficient range"))
    ν ≥ 0 || throw(ArgumentError("ν must be nonnegative"))
    gb = BigFloat(g)
    F = zero(gb)
    for j in M+1:-1:1
        F = F * gb + BigFloat(f[j])
    end
    return 2sqrt(2 / (BigFloat(π) * gb)) * (4 / gb)^ν /
           factorial(big(ν)) * exp(-1 / (3gb)) * F
end

"Ground-state coefficients e₀…e_M in g, using BW order l = 2m."
function energy_coefficients(M::Int)
    pot = Potential([1//2, 0//1, -1//1])
    A, e = initialize_Akl_eps(pot, 0, 2M)
    fill_Akl!(A, e, pot, 0, 2M)
    return e[1:2:end]
end

"""
Fit e_m/e_(m-1) = α m + β + Σ_(j=1)^p c_j/m^j at p+2 spaced orders.
No action or coupling power is inserted. Returns numerical estimates, not an
analytic derivation or a convergence bound. Normalization uses the assumed
single-cut dispersion relation, and is sensitive to errors in A and b.
"""
function ratio_extraction(e; last::Int, p::Int=4, stride::Int=2)
    orders = collect(last-stride*(p+1):stride:last)
    first(orders) ≥ 2 || throw(ArgumentError("not enough coefficients"))
    X = ones(Rat, length(orders), p+2)
    X[:,1] .= orders
    for i in eachindex(orders), j in 3:p+2
        X[i,j] = 1 // big(orders[i])^(j-2)
    end
    y = [e[m+1] / e[m] for m in orders]
    fit = X \ y
    action = BigFloat(1 / fit[1])
    power = BigFloat(1 + fit[2] / fit[1])
    # Γ(m+b) evaluated without an external special-function dependency:
    # Stirling's log Γ with six Bernoulli terms, m ≥ 40 in the experiment.
    z = BigFloat(last) + power
    logΓ = (z - 1//2) * log(z) - z + log(2BigFloat(π))/2
    for (j, B) in enumerate((1//6, -1//30, 1//42, -1//30, 5//66, -691//2730))
        logΓ += BigFloat(B) / (2j * (2j-1) * z^(2j-1))
    end
    C = exp(log(BigFloat(π)) + log(-BigFloat(e[last+1])) +
            (last + power) * log(action) - logΓ)
    # The 1/m ratio coefficient is -d₁ in this convention. This uses no
    # externally supplied fluctuation coefficient, but remains a finite-data fit.
    d1 = p ≥ 1 ? -BigFloat(fit[3]) : zero(action)
    Ccorrected = C / (1 + d1 * action / (last + power - 1))
    return (; action, power, C, d1, Ccorrected, orders)
end

end
