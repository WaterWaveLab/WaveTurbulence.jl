# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Exact radial energy and elevation slopes" begin
    gravity = kz_slopes(:gravity_direct)
    inverse = kz_slopes(:gravity_inverse)
    capillary = kz_slopes(:capillary_direct)
    @test (gravity.E_k, gravity.S_k, gravity.S_ω) == (-5//2, -5//2, -4)
    @test (inverse.E_k, inverse.S_k, inverse.S_ω) == (-7//3, -7//3, -11//3)
    @test (capillary.E_k, capillary.S_k, capillary.S_ω) == (-7//4, -15//4, -17//6)
    @test values(gravity.parameter_exponents) == (1//2, -1//2, 1)
    @test values(inverse.parameter_exponents) == (2//3, -1//3, 1)
    @test values(capillary.parameter_exponents) == (1//4, -3//4, 1//6)
    @test gravity.flux_exponent == inverse.flux_exponent == 1//3
    @test capillary.flux_exponent == 1//2
    @test (gravity.C0, inverse.C0, capillary.C0) == (2.75, nothing, 6.97)
    @test gravity.breaking_flux ≈ (0.0728*9.80665/1000)^(3/4)
    @test capillary.crossover_wavenumber ≈ sqrt(1000*9.80665/0.0728)
    @test capillary.parameter ≈ 0.0728/1000
    # Energy density per radial wavenumber has dimensions L⁴/T². Elevation
    # densities have L³ per inverse length and L² T per frequency.
    for (N, cascade) in ((3, :direct), (4, :direct), (4, :inverse), (6, :inverse)), b in (1//2, 3//2, 5//4)
        s = kz_slopes(; N, b, cascade)
        p, a = s.flux_exponent, s.a_exponents
        m = cascade === :direct ? 3 : 2
        @test 3p + b*a.E_k - s.E_k == 4 && -m*p - a.E_k == -2
        @test 3p + b*a.S_k - s.S_k == 3 && -m*p - a.S_k == 0
        @test 3p + b*a.S_ω == 2 && -m*p - a.S_ω - s.S_ω == 1
        @test s.S_k + 1 == b*(s.S_ω + 1)
    end
    @test kz_slopes(; N = 3, b = 1.5).S_ω ≈ -17/6
end

@testset "Variance under the gravity change of variable and equilibrium" begin
    for T in (Float32, Float64, Double64, BigFloat)
        g, α, σ = T(4), T(1)/16, T(2)
        k = T[1, 4, 9]
        ω = sqrt.(g .* k)
        a = phillips_spectrum(ω; gravity = g, α)
        b = phillips_spectrum(k; variable = :wavenumber, α)
        @test eltype(a.values) == eltype(b.values) == T
        @test a.exponent == -5 && b.exponent == -3 && a.α == α
        @test a.values ≈ α*g^2 ./ ω.^5
        @test b.values ≈ α ./ (2 .* k.^3)
        @test b.values ≈ a.values .* (g ./ (2 .* ω))
        @test phillips_spectrum(only(ω[1:1]); gravity = g, α).values == a.values[1]
        action = thermal_equilibrium(ω; temperature = 2, chemical_potential = -1)
        energy = thermal_equilibrium(k; temperature = 2, mode = :energy)
        @test action.values ≈ 2 ./ (ω .- 1)
        @test thermal_equilibrium(k; variable = :wavenumber, dispersion = x -> 2sqrt(x)).values ≈ inv.(ω)
        @test energy.values == fill(2, 3)
        @test thermal_equilibrium(ω; temperature = 2).values .* ω ≈ energy.values
        opts = (; mode = :capillary, surface_tension = σ, temperature = 3)
        sk = thermal_equilibrium(k; opts..., variable = :wavenumber)
        sw = thermal_equilibrium(ω; opts...)
        @test sk.values ≈ 3 ./ (2T(π)*σ .* k)
        @test sw.values ≈ 2 ./ (σ .* ω)
        @test eltype(sk.values) == eltype(action.values) == eltype(energy.values) == T
        @test thermal_equilibrium(T(2); opts...).values == sw.values[1]
    end
end

@testset "Independent estimates of loss of weakness" begin
    for T in (Float32, Float64, Double64, BigFloat)
        k = T[1, 2, 4]
        g = nonlinearity_ratio(k; energy_flux = 8, gravity = 8)
        c = nonlinearity_ratio(k; energy_flux = 8, regime = :capillary, surface_tension = 4, density = 2)
        i = nonlinearity_ratio(k; action_flux = 2, gravity = 8)
        @test eltype(g.ratio) == eltype(c.ratio) == eltype(i.ratio) == T
        @test g.breakdown_wavenumber ≈ 2 && c.breakdown_wavenumber ≈ 2 && i.breakdown_wavenumber ≈ 2
        @test g.ratio ≈ k ./ 2
        @test c.ratio ≈ sqrt(T(8)) ./ (2 .* k).^(T(3)/4)
        @test i.ratio ≈ (k ./ 2).^(T(4)/3)
        @test g.weak == i.weak == [true, false, false]
        @test c.weak == [false, false, true]
        a = nonlinearity_ratio(k; broadening = [1, 2, 3], dispersion = x -> 2x)
        @test a.ratio == T[0.5, 0.5, 0.375] && isnothing(a.breakdown_wavenumber)
        b = nonlinearity_ratio(k; spectrum = (; wavenumbers = k, density = 1 ./ k))
        @test b.ratio ≈ k && b.breakdown_wavenumber == 1
        @test nonlinearity_ratio(k; spectrum = x -> inv(x)).ratio ≈ k
        @test nonlinearity_ratio(reverse(k); broadening = x -> x/3, dispersion = x -> 1).breakdown_wavenumber ≈ 3
    end
    crossing = kz_slopes(:gravity_direct)
    for regime in (:gravity, :capillary)
        r = nonlinearity_ratio(crossing.crossover_wavenumber; regime, energy_flux = crossing.breaking_flux)
        @test only(r.ratio) ≈ 1
    end
end

@testset "Unphysical arguments" begin
    @test_throws "regime" kz_slopes(:gravity)
    @test_throws "N" kz_slopes(; N = 2, b = 0.5)
    @test_throws "even N" kz_slopes(; N = 3, b = 1.5, cascade = :inverse)
    @test_throws "exponent" kz_slopes(; N = 4, b = Inf)
    @test_throws "surface_tension" kz_slopes(:capillary_direct; surface_tension = 0)
    @test_throws "positive" phillips_spectrum([1, 0])
    @test_throws "variable" phillips_spectrum(1; variable = :time)
    @test_throws "α" phillips_spectrum(1; α = -1)
    @test_throws "chemical_potential" thermal_equilibrium(1; chemical_potential = -1)
    @test_throws "temperature" thermal_equilibrium(1; temperature = -2)
    @test_throws "mode" thermal_equilibrium(1; mode = :other)
    @test_throws "positive" thermal_equilibrium(0; mode = :capillary)
    @test_throws "exactly one" nonlinearity_ratio(1; energy_flux = 1, action_flux = 2)
    @test_throws "action_flux" nonlinearity_ratio(1; action_flux = 1, regime = :capillary)
    @test_throws "broadening" nonlinearity_ratio(1; broadening = -1)
    @test_throws "spectrum" nonlinearity_ratio([1, 2]; spectrum = [1, -2])
    @test_throws "same wavenumber" nonlinearity_ratio([1]; spectrum = (; wavenumbers = [2], density = [3]))
end

@testset "Overflow-safe benchmark evaluations" begin
    @test kz_slopes(:gravity_direct; gravity = 1e200, surface_tension = 1e200, density = 1).breaking_flux ≈ 1e300 rtol = 1e-12
    @test kz_slopes(; N = 4, b = 2^62).E_k == kz_slopes(; N = 4, b = big(2)^62).E_k
    @test phillips_spectrum(1e160; gravity = 1e300).values ≈ 8.1e-203 rtol = 1e-12
    @test phillips_spectrum(1e150; α = 1e150, variable = :wavenumber).values ≈ 5e-301 rtol = 1e-12
    @test thermal_equilibrium(1e308; chemical_potential = 1e308, temperature = 1e308).values ≈ 0.5 rtol = 1e-12
    @test thermal_equilibrium(1e150; variable = :wavenumber).values > 0
    @test nonlinearity_ratio(1e-150; spectrum = 1e-180).ratio[1] ≈ 1e-315 rtol = 1e-12
    @test all(isfinite, nonlinearity_ratio([1e-150, 1e150]; gravity = 0, broadening = 1).ratio)
end
