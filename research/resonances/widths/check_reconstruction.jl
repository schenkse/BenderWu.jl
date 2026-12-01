include("WidthReconstruction.jl")
using .WidthReconstruction, BenderWu, Test, Printf

println("Julia ", VERSION, "; threads = ", Threads.nthreads())
elapsed = @elapsed data = quartic_fluctuations(8)
@testset "exact leading-exponential reconstruction" begin
    @test data.ep[2:4] == [-3//2, -59//8, -1041//16]
    @test data.a[1:2] == [59//24, 347//32]
    @test data.f[1:4] == [1, -95//24, -13259//1152, -8956043//82944]
    # Check exp(-a) through its defining differential equation, coefficientwise.
    @test all(m * data.h[m+1] +
              sum(j * data.a[j] * data.h[m-j+1] for j in 1:m) == 0 for m in 1:8)
    # Check the DU relation after differentiating in g, including g^0 and g^1.
    @test data.ep[1] == 1 && data.ep[2] == -3//2
    @test all(data.ep[m+2] == -3m * data.a[m] for m in 1:8)
    @test all(quartic_fluctuations(1; ν).f[2] ==
              -(102ν^2 + 174ν + 95)//24 for ν in 0:4)
    # An independent energy coefficient check using the core iterative path.
    pot = Potential([1//2, 0//1, -1//1])
    es = energy_coefficients(9)
    @test all(es[m+1] == find_epoly(2m, pot)[1] for m in 1:9)
end
println("exact f_m (m = 0:8):")
for (j, f) in enumerate(data.f)
    println(j-1, "  ", f)
end
@printf("exact reconstruction runtime including compilation: %.3f s\n", elapsed)

elapsed_large = @elapsed es = energy_coefficients(140)
setprecision(256) do
    println("Ratio fits without supplied action/power; C has unremoved O(1/m) fluctuation bias")
    println("last  p  A_estimate          b_estimate          C_raw              d1_estimate        C_corrected")
    for last in (40, 60, 80, 100, 120, 140), p in (2, 4)
        r = ratio_extraction(es; last, p)
        @printf("%3d   %d  %.12f      %.12f      %.12f      %.12f      %.12f\n",
                last, p, r.action, r.power, r.C, r.d1, r.Ccorrected)
    end
end
@printf("BW physical orders 0:140 runtime including compilation: %.3f s\n", elapsed_large)
