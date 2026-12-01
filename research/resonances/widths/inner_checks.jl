# Exact checks for the inner sensitivity hierarchy and Liouville transform.
# Run from the repository root with:
# julia --project=research/resonances research/resonances/widths/inner_checks.jl
using BenderWu, Test

const Rat = Rational{BigInt}

function sensitivity_table(M=3, K=32)
    pot = Potential([1//2, 0//1, -1//1])
    A, eps = initialize_Akl_eps(pot, 0, 2M)
    fill_Akl!(A, eps, pot, 0, 2M)
    e = [eps[2m+1] for m in 0:M]
    P = zeros(Rat, K+1, M+1)
    for m in 0:M, k in 0:min(K, size(A, 1)-1)
        P[k+1, m+1] = A[k+1, 2m+1]
    end
    R = zeros(Rat, K+1, M+1)
    for m in 0:M, k in 0:2:K-2
        source = -2P[k+1, m+1]
        m > 0 && k >= 4 && (source -= 2R[k-3, m])
        for j in 1:m
            source -= 2e[j+1] * R[k+1, m-j+1]
        end
        R[k+3, m+1] = (2k * R[k+1, m+1] + source) // ((k+2)*(k+1))
    end
    return e, P, R
end

e, P, R = sensitivity_table()
@testset "inner hierarchy" begin
    @test e == Rat[1//2, -3//4, -21//8, -333//16]
    @test P[3:2:5, 2] == Rat[3//4, 1//4]
    # Independent closed form from integrating the Gaussian source twice.
    for n in 1:16
        @test R[2n+1, 1] == -(big(2)^(2n-1)*factorial(big(n-1))) // factorial(big(2n))
    end
    # Substitute every computed Taylor coefficient in the differential equation.
    for m in 0:3, k in 0:30
        residual = (k+2)*(k+1)*R[k+3,m+1] - 2k*R[k+1,m+1] + 2P[k+1,m+1]
        m > 0 && k >= 4 && (residual += 2R[k-3,m])
        residual += sum((2e[j+1]*R[k+1,m-j+1] for j in 1:m); init=zero(Rat))
        @test iszero(residual)
    end
end

@testset "Liouville coordinate at first order" begin
    # For f = ax³+bx, the g coefficient of
    # y'²(y²/4-B) - {y,x}/2 is 8ax⁴+(4b-12Ba)x²-4Bb-3a.
    for B in Rat[1//2, 3//2, 7//2, 2//3]
        a, b = -1//4, -3B/4
        e1 = -3B^2/2 - 3//8
        @test 8a == -2
        @test 4b - 12B*a == 0
        @test -4B*b - 3a == -2*e1
    end
end

@testset "barrier transport primitive" begin
    # Exact rational pointwise substitution, no numerical derivative or fitting.
    # S0 = f(s)/(2q), q²=(1-s²)/2; V'(s) is S1*dq/ds.
    for s in Rat[1//10, 1//3, 2//3, 9//10]
        f = 1/s + 1/s^2 - 2
        fp = -1/s^2 - 2/s^3
        S0prime = -f/(1-s^2) - fp/s
        S0square = f^2/(2*(1-s^2))
        S1dqds = -(-3//2 + S0prime + S0square)/(2*(1-s^2))
        Vprime = -5/(4s^4) - 1/s^3 - 1/(4s^2) - 1/(2*(s+1)^2)
        @test S1dqds == Vprime
        # In the canonical turning wave, the atanh terms from K and T1 cancel.
        # Keep their rational remainders separately from the Riccati primitive.
        Kcorrection = 1/(4s) - s/(8*(1-s^2))
        amplitudecorrection = 1/(2s^2*(1-s^2))
        quantumcorrection = 5/(12s^3) - 3s/(8*(1-s^2))
        V = 5/(12s^3) + 1/(2s^2) + 1/(4s) + 1/(2*(s+1))
        @test Kcorrection + amplitudecorrection + quantumcorrection == V
    end
    @test 5//12 + 1//2 + 1//4 + 1//4 == 17//12
end

println("energy coefficients e[0:3] = ", e)
for m in 0:3
    println("R_", m, " Taylor coefficients x² through x¹⁰ = ", R[3:2:11, m+1])
end
println("All inner, Liouville, and barrier-transport checks passed.")

# Independent quadrature checks the moving-turning-point action derivatives.
# The t² substitution removes the square-root endpoint before Simpson integration.
function barrier_action(q, epsilon, n=8192)
    discriminant = sqrt(1 - 16epsilon)
    a2, b2 = (1-discriminant)/4, (1+discriminant)/4
    b = sqrt(b2)
    delta = b-q
    integrand(t) = 2delta*t^2*sqrt(2delta*(2b-delta*t^2)*((b-delta*t^2)^2-a2))
    h = 1/n
    total = integrand(0.0) + integrand(1.0)
    total += sum(4integrand(i*h) for i in 1:2:n-1)
    total += sum(2integrand(i*h) for i in 2:2:n-2)
    return h*total/3
end

q = 0.3
s = sqrt(1-2q^2)
I3 = -2/s + s/(1-s^2) + 3atanh(s)
println("moving-turning-point action: epsilon, remainder / epsilon^3")
for epsilon in [0.001, 0.0005, 0.00025]
    K = barrier_action(q, epsilon)
    K2 = s^3/6 - epsilon*atanh(s) - epsilon^2*I3/2
    println(epsilon, " ", (K-K2)/epsilon^3)
    @test abs(K - barrier_action(q, epsilon, 4096)) < 2e-14
    @test abs((K-K2)/epsilon^3) < 40
end
