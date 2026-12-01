# Independent fixed-coupling validation. No asymptotic width enters root finding.
include("WidthReconstruction.jl")
include("../Resonances.jl")
module CS
include("../reference_complex_scaling.jl")
end
using .WidthReconstruction, .Resonances, BenderWu, Test, Printf, LinearAlgebra

digits(x, y) = iszero(x-y) ? 999.0 : Float64(-log10(abs((x-y)/y)))
function conjugate_digits(E, Ec)
    setprecision(max(precision(real(E)), precision(real(Ec)))) do
        digits(imag(Ec), -imag(E))
    end
end
println("Julia ", VERSION, "; threads = ", Threads.nthreads())
println("CPU: ", Sys.cpu_info()[1].model, "; BLAS threads = ", BLAS.get_num_threads())
println("All couplings exact rational; BigFloat runs serialized; times include compilation, no performance comparison.")
const F = quartic_fluctuations(8).f
const GS = (1//1000, 1//500, 1//200, 1//100, 1//50, 1//20, 1//10)

function termination_root(g; bits, N, angle=-1//4, E0=nothing)
    setprecision(bits) do
        pot = Potential([1//2, 0//1, -g])
        β = cis(angle * big(π))
        seed = isnothing(E0) ? bw_seed(pot, 0) : Complex{BigFloat}(E0)
        E, ok, _ = newton(E -> termination(pot, E; N, β), seed)
        @test ok
        return E
    end
end

function main()
elapsed = @elapsed begin
    println("\nGround-state continuation from small g; comparison changes N, precision, and Gaussian independently")
    println("g bits N Re(E) Im(E) Gamma digits_Im_N digits_Im_precision digits_Im_gauge digits_Im_conjugation")
    roots = Dict{Rational{Int},Complex{BigFloat}}()
    previous = nothing
    for g in GS
        bits = g ≤ 1//500 ? 900 : 512
        N = g ≤ 1//500 ? 3000 : 1800
        E = termination_root(g; bits, N, E0=previous)
        EN = termination_root(g; bits, N=N+400, E0=E)
        EP = termination_root(g; bits=bits+160, N=N+400, E0=E)
        EB = termination_root(g; bits=bits+160, N=N+400, angle=-1//3, E0=E)
        EC = termination_root(g; bits, N=N+400, angle=1//4, E0=conj(E))
        @test imag(EP) < 0
        @test minimum((digits(imag(EN),imag(EP)), digits(imag(EB),imag(EP)),
                       conjugate_digits(EP, EC))) > 25
        roots[g] = EP
        previous = EP
        @printf("%-7s %4d %4d %.22e %.22e %.22e %.1f %.1f %.1f %.1f\n", g, bits, N,
                real(EP), imag(EP), -2imag(EP), digits(imag(E),imag(EN)),
                digits(imag(EN),imag(EP)), digits(imag(EB),imag(EP)), conjugate_digits(EP, EC))
    end

    println("\nIndependent complex scaling: θ=π/6; M counts full HO states before parity reduction")
    println("g bits M Re(E_CS) Im(E_CS) digits_Im_vs_termination digits_Im_vs_previous_M seconds")
    for g in (1//10, 1//50, 1//1000)
        bits = g == 1//1000 ? 900 : 512
        Ms = g == 1//1000 ? (400,600,800) : (200,300,400)
        previous_cs = nothing
        for M in Ms
            t = @elapsed ref = setprecision(bits) do
                CS.resonance(:quartic, g, 0; θ=big(π)/6, M, prec=bits).E
            end
            d = digits(imag(ref),imag(roots[g]))
            dm = isnothing(previous_cs) ? NaN : digits(imag(ref),imag(previous_cs))
            @printf("%-7s %4d %4d %.22e %.22e %.1f %.1f %.3f\n",
                    g, bits, M, real(ref), imag(ref), d, dm, t)
            previous_cs = ref
        end
        @test digits(imag(previous_cs),imag(roots[g])) > 25
        # Precision and angle changed separately at the largest basis size.
        high = setprecision(bits+160) do
            CS.resonance(:quartic, g, 0; θ=big(π)/6, M=last(Ms), prec=bits+160).E
        end
        rotated = setprecision(bits+160) do
            CS.resonance(:quartic, g, 0; θ=big(3)/10, M=last(Ms), prec=bits+160).E
        end
        @printf("%-7s CS digits_Im precision %.1f angle %.1f\n", g,
                digits(imag(high),imag(previous_cs)), digits(imag(rotated),imag(high)))
        @test min(digits(imag(high),imag(previous_cs)),digits(imag(rotated),imag(high))) > 25
    end

    setprecision(512) do
        println("\nF_exact = -Im(E) / [sqrt(2/(πg)) exp(-1/(3g))]")
        println("g F_exact relative_width_error_M0 M1 M2 M4 M8; (F-S2)/g^3, (F-S4)/g^5")
        for g in GS
            gb = BigFloat(g)
            Γ = -2imag(roots[g])
            Fexact = Γ / leading_width(g, F; M=0)
            errs = [leading_width(g, F; M)/Γ-1 for M in (0,1,2,4,8)]
            S(M) = sum(BigFloat(F[j+1]) * gb^j for j in 0:M)
            @printf("%-7s %.16f % .5e % .5e % .5e % .5e % .5e % .9f % .9f\n",
                    g, Fexact, errs..., (Fexact-S(2))/gb^3, (Fexact-S(4))/gb^5)
        end
        @printf("Predicted residual limits f3=%.12f, f5=%.12f\n", BigFloat(F[4]), BigFloat(F[6]))
    end
end
@printf("total spectral validation %.3f s\n", elapsed)
end
@testset "componentwise spectral validation" begin
    main()
end
