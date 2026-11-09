# Part B illustration: expand the root E_N(g) of the termination condition
# a_N(E; g, β) = 0 in powers of g at fixed N (a Bender–Wu-type expansion of the
# resonance quantization condition) and compare with the ordinary BW
# coefficients of V = x²/2 - g x⁴ from BenderWu.jl. Prediction (report §5):
# for β in the resonance window, the anti-resonance window, and β = 1 alike,
# e_{N,k} → ε_k (real) as N → ∞, i.e. the outgoing condition is invisible to
# every finite order; only the window α ∈ (2π/3, 4π/3) changes the series
# (it selects -E_AHO).
include(joinpath(@__DIR__, "..", "Resonances.jl"))
using .Resonances, BenderWu, Printf

const K = 6   # orders in g

# Truncated power series in g (coefficients 0:K).
smul(a, b) = [sum(a[i+1] * b[j-i+1] for i in 0:j) for j in 0:K]

# a_N(E(g), g) as a power series in g for V = x²/2 - g x⁴ and Gaussian b.
function aN_series(E, b, N)
    T = eltype(E)
    one_ = [i == 0 ? one(T) : zero(T) for i in 0:K]
    gser = [i == 1 ? one(T) : zero(T) for i in 0:K]
    a = [zeros(T, K + 1) for _ in 0:N]
    a[1] = one_
    for k in 0:N-2
        c = (2b * k + b) .* one_ .- 2 .* E
        s = smul(c, a[k+1])
        k ≥ 2 && (s .-= (b^2 - 1) .* a[k-1])
        k ≥ 4 && (s .-= 2 .* smul(gser, a[k-3]))
        a[k+3] = s ./ ((k + 2) * (k + 1))
    end
    return a[N+1]
end

# Solve a_N(E(g), g) = 0 order by order: e_0 by Newton at g = 0, then
# e_k = -[a_N(E_{<k})]_k / ∂_E a_N(e_0, 0).
function root_series(b, N; E0 = big"0.5")
    pot0 = Potential([1//2])                      # g = 0: harmonic oscillator
    e0 = newton(E -> termination(pot0, E; N, β = b), E0; maxiter = 200)[1]
    dE = termination(pot0, e0; N, β = b)[2]
    E = zeros(Complex{BigFloat}, K + 1); E[1] = e0
    for k in 1:K
        E[k+1] = -aN_series(E, b, N)[k+1] / dE
    end
    return E
end

setprecision(512) do
    pot = Potential([1//2, 0//1, -1//1])          # BW series in powers of g
    Akl, ε = initialize_Akl_eps(pot, 0, 2K)
    fill_Akl!(Akl, ε, pot, 0, 2K)
    bw = [ε[2k+1] for k in 0:K]
    println("BW coefficients ε_k (coefficient of g^k):")
    println("  ", join((string(Rational{BigInt}(x)) for x in bw), ", "))
    # -E_AHO(g) = -Σ ε_k (-g)^k: the series selected by the window around α = π.
    aho = [-(-1)^k * bw[k+1] for k in 0:K]
    for (lbl, α, target) in (("resonance window, α = -π/4, target ε_k", -big(π) / 4, bw),
                             ("anti-resonance window, α = +π/4, target ε_k", big(π) / 4, bw),
                             ("real Gaussian, α = 0, target ε_k", zero(BigFloat), bw),
                             ("-E_AHO window, α = π, target -(-1)^k ε_k", big(π), aho))
        println("\n", lbl, ":  max_k |e_{N,k} - target_k| / |target_k| and max_k |Im e_{N,k}|, k = 0:$K")
        for N in (40, 80, 160, 320)
            e = root_series(cis(α), N; E0 = α == big(π) ? big"-0.5" : big"0.5")
            rel = maximum(abs(e[k+1] - target[k+1]) / abs(target[k+1]) for k in 0:K)
            im_ = maximum(abs(imag(x)) for x in e)
            @printf("  N = %4d   rel. dev. %.2e   max |Im| %.2e   e_N = [%s]\n", N, rel, im_,
                    join((@sprintf("%.6g", real(x)) for x in e[1:4]), ", ") * ", …")
        end
    end
end
