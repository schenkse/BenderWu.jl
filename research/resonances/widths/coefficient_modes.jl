# Local checks of the joint small-g / large-k coefficient asymptotics.
# Run: julia --project=research/resonances research/resonances/widths/coefficient_modes.jl
# No packages outside Julia's standard library are required.
using LinearAlgebra, Printf, Test

const κstar = 16 / 27
const zstar = 9 / 4
const αairy = cbrt(9 / 64)

# The Airy equation v''=s*v with v(0)=1 and v'(0)=0, evaluated as an entire series.
function airy_even(s)
    a = zeros(typeof(s), 100)
    a[1] = 1
    for n in 1:97
        a[n+3] = a[n] / ((n+2)*(n+1))
    end
    return evalpoly(s, a)
end

function roots(κ)
    # z³ -(2/κ)z² +2/κ²=0; eigvals of its companion matrix.
    zs = eigvals(ComplexF64[0 0 -2/κ^2; 1 0 0; 0 1 2/κ])
    return [abs(imag(z)) < 1e-12 ? complex(real(z),0.0) : z for z in zs]
end

# Choose the root continuous from zref. Used only away from the double root.
function mode(κ, zref; E=0.5)
    zs = roots(κ)
    z = zs[argmin(abs.(zs .- zref))]
    y = inv(z)
    s = κ/y-1
    Φ = y/2 + (1-s^3)/6 - κ*log(y)/2
    # Spatial WKB transport followed by a Cauchy saddle. Arbitrary common
    # normalization, including sqrt(g/2π), cancels from the residual.
    q = sqrt(y)
    G = log(q/(1+s))
    H = 2κ-2y^2/s
    amp = exp(-E*G) / sqrt(q*s*H)
    return Φ, amp, z
end

function mode_residual(κ, z, g)
    Φ, A, z = mode(κ, z)
    ratio(t) = begin
        Φt, At, _ = mode(κ+t*g, z)
        # Continue the square root of the saddle Hessian, rather than resetting
        # its principal sign independently at neighboring sample points.
        abs(At/A-1) > abs(-At/A-1) && (At = -At)
        At/A*exp((Φt-Φ)/g)
    end
    terms = [(κ^2+3g*κ+2g^2)*ratio(2), -(2κ), 2ratio(-4)]
    return abs(sum(terms)) / sum(abs, terms)
end

# Exact scaled recurrence at E=1/2, with its double-root exponential removed.
# All three initial values come from the leading local Airy function, so this
# tests the local uniform equation, not the unknown physical Stokes multiplier.
function airy_recurrence(g; L=2.0)
    scale = g^(2/3)
    k0 = 2round(Int, (κstar-L*scale)/(2g))
    k1 = 2round(Int, (κstar+L*scale)/(2g))
    ks = collect(k0-4:2:k1)
    s(k) = -αairy*(g*k-κstar)/scale
    d = zeros(length(ks))
    d[1:3] = airy_even.(s.(ks[1:3]))
    for i in 3:length(ks)-1
        k = ks[i]
        d[i+1] = (2g*k*d[i]-2zstar^(-2)*d[i-2]) /
                 (g^2*(k+2)*(k+1)*zstar)
    end
    v = airy_even.(s.(ks))
    err = maximum(abs.(d-v))/maximum(abs, v)
    samples = [(g*ks[i], d[i], v[i]) for i in
               unique([3, argmin(abs.(g.*ks .- κstar)), length(ks)])]
    return err, samples
end

@testset "coefficient characteristic and fold" begin
    @test κstar^2*zstar^3-2κstar*zstar^2+2 ≈ 0 atol=1e-14
    @test 3κstar^2*zstar^2-4κstar*zstar ≈ 0 atol=1e-14
    @test 2κstar*zstar-2 ≈ 2/3
    @test κstar^2*zstar+8/zstar^2 ≈ 64/27
    for κ in (0.2, 0.4, 0.58, 0.61, 0.8), z in roots(κ)
        y = inv(z)
        s = κ/y-1
        @test s^2 ≈ 1-2y atol=1e-11
        r1, r2 = mode_residual(κ,z,1e-3), mode_residual(κ,z,5e-4)
        @test 3 < r1/r2 < 5
    end
    err1, _ = airy_recurrence(1e-5)
    err2, _ = airy_recurrence(1e-8)
    @test 8 < err1/err2 < 12
end

println("Julia ", VERSION, "; Float64 local asymptotic checks; E=1/2, beta=1")
println("Transport residual / g^2, away from the fold")
println("kappa branch Re(z) Im(z) g=1e-3 g=5e-4 g=2.5e-4")
for κ in (0.2, 0.4, 0.58, 0.61, 0.8)
    for (j,z) in enumerate(sort(roots(κ), by=x->(real(x),imag(x))))
        rs = [mode_residual(κ,z,g)/g^2 for g in (1e-3,5e-4,2.5e-4)]
        @printf("%.3f %d %.6f %+.6f %.5g %.5g %.5g\n", κ,j,real(z),imag(z),rs...)
    end
end
println("Local Airy recurrence comparison across kappa=16/27")
println("g max_error error/g^(1/3)")
for g in (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8)
    err, samples = airy_recurrence(g)
    @printf("%.1e %.6g %.6g\n",g,err,err/cbrt(g))
    if g in (1e-4,1e-8)
        for (κ,d,v) in samples
            @printf("  kappa=%.10f normalized recurrence=%.9f Airy=%.9f\n",κ,d,v)
        end
    end
end
