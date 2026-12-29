# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Sub-bin displacement and truncated peaks" begin
    ω = 0:0.25:4
    g = exp.(-((ω .- 2.07) ./ 0.4).^2)
    p = max.(0, 1 .- (ω .- 2.07).^2)
    s = (; frequencies = ω, wavenumbers = [-1, 0, 1], density = [g'; zeros(1, 17); p'])
    a = dispersion_ridge(s; dispersion = k -> 2k, method = :logparabolic)
    b = dispersion_ridge(s; dispersion = k -> 2k, window = 0.5)
    @test a.peak[1] ≈ 2.07 && a.peak_density[1] ≈ 1
    @test b.peak[3] ≈ 2.07 && b.peak_density[3] ≈ 1
    @test b.shift[3] ≈ 0.07 && b.relative_shift[3] ≈ 0.035
    @test b.linear == [2, 0, 2] && isnan(b.peak[2]) && isnan(b.relative_shift[2])
    @test all(isnan, dispersion_ridge(s; min_power = 1.1).peak)
    @test all(isnan, dispersion_ridge(s; window = (6, 7)).peak)
    @test dispersion_ridge(s; method = :bin).peak[3] == 2
    @test dispersion_ridge(s; method = :centroid).peak[3] ≈ dot(p[8:10], ω[8:10])/sum(p[8:10])
    # A remote stronger line must not affect a local estimate.
    line = [0 1 4 2 0 0 9]
    local_s = (; frequencies = 1:7, wavenumbers = [3], density = line)
    options = (; dispersion = identity, window = k -> 2)
    width = spectral_broadening(local_s; options...)
    @test only(width.width) ≈ 1 + 2/3
    @test only(width.nonlinear_time) ≈ 3/5
    @test only(width.center) ≈ 3.1
    rms = spectral_broadening(local_s; options..., method = :rms)
    @test only(rms.width)^2 ≈ (1.1^2 + 4*0.1^2 + 2*0.9^2)/7
    @test isnan(only(spectral_broadening(local_s).width))
    @test isnan(spectral_broadening(s; method = :rms).width[2])
    narrow = (; local_s..., density = [0 0 1 0 0 0 0])
    @test isinf(only(spectral_broadening(narrow; method = :rms).nonlinear_time))
end

@testset "Integrate disjoint free, harmonic and residual bands" begin
    # The free frequencies are 2 and 8. The second harmonics are 1 and 4.
    s = (; frequencies = 0:0.5:10, wavenumbers = [1, 2], density = zeros(2, 21))
    s.density[1, [3, 5, 21]] = [3, 4, 7]
    s.density[2, [9, 17, 21]] = [6, 5, 8]
    options = (; dispersion = k -> 2k^2, harmonics = [2, 2], width = k -> 0.1)
    a = bound_free_split(s; options...)
    @test a.per_wavenumber.free == [2, 2.5]
    @test a.per_wavenumber.bound == [1.5, 3]
    @test a.per_wavenumber.residual == [3.5, 4]
    @test (a.free, a.bound, a.residual) == (4.5, 4.5, 7.5)
    @test a.fractions.free ≈ 9/33 && a.fractions.residual ≈ 15/33
    @test sum(a.fractions) == 1
    @test bound_free_split(s; options..., nyquist = true).residual == 3.75
    @test bound_free_split(s; options..., carrier = 1).bound == 1.5
    @test bound_free_split(s; options..., width = [10, 10]).fractions.free == 1
    rng = StableRNG(14)
    for _ in 1:40
        rand!(rng, s.density)
        split = bound_free_split(s; options...)
        @test sum(split.fractions) == 1
        @test split.free + split.bound + split.residual ≈ sum(s.density)/2
    end
    u = [cospi(i/4 - j/2) + (-1)^j for i in 0:7, j in 0:15]
    st = space_time_spectrum(u; dt = π/8, taper = x -> 1)
    split = bound_free_split(st; dispersion = k -> 4k, width = 0.1, nyquist = true)
    @test split.free ≈ 1/2 && split.residual ≈ 1
end

@testset "The exact derivative, kinetic scalings and five regimes" begin
    k = [1.0, 4, 9]
    bulk = turbulence_timescales(k; energy_flux = 8, gravity = 4, surface_tension = 0,
                                 viscosity = 0.01, box_length = 6π)
    @test bulk.frequencies ≈ 2sqrt.(k)
    @test bulk.group_velocity ≈ inv.(sqrt.(k))
    @test bulk.discreteness_time ≈ 6sqrt.(k)
    @test bulk.nonlinear_time ≈ 0.5 .* k.^(-1.5)
    @test bulk.dissipation_time ≈ 50 ./ k.^2
    @test bulk.ratios.linear_nonlinear ≈ k
    @test bulk.ratios.nonlinear_dissipation ≈ 0.01sqrt.(k)
    @test bulk.ratios.nonlinear_discreteness ≈ 1 ./ (24 .* k.^2)
    film = turbulence_timescales(k; energy_flux = 4, regime = :capillary, gravity = 0,
                                  density = 1, surface_tension = 16, surface_film = true)
    @test film.nonlinear_time ≈ k.^(-0.75)
    @test film.group_velocity ≈ 6sqrt.(k)
    @test film.dissipation_time ≈ 2sqrt(2) ./ (k .* sqrt.(1e-6 .* film.frequencies))
    inverse = turbulence_timescales(k; action_flux = 8, gravity = 64)
    @test inverse.nonlinear_time ≈ 0.5 .* k.^(-11/6)
    custom = turbulence_timescales(k; dispersion = x -> 3x^2, box_length = 6π, broadening = x -> 1/x)
    @test custom.discreteness_time ≈ inv.(k) rtol = 1e-8
    @test custom.nonlinear_time == k
    t = turbulence_timescales(ones(5); dispersion = x -> 10x, box_length = 10π,
                               nonlinear_time = [0.05, 0.2, 2, 5, 100], viscosity = 0.01)
    @test t.regime == [:strongly_nonlinear, :kinetic, :mesoscopic, :discrete, :dissipative]
    for T in (Float32, Float64, Double64, BigFloat)
        x = T[1, 2, 3]
        s = (; wavenumbers = x, frequencies = x, density = T[0 2 0; 1 3 1; 1 4 1])
        @test eltype(dispersion_ridge(s).peak) == T
        @test eltype(spectral_broadening(s).width) == T
        @test bound_free_split(s; dispersion = identity, width = 0).free isa T
        q = turbulence_timescales(x; gravity = 3, density = 2, surface_tension = 1,
                                   depth = 1, energy_flux = 1, box_length = 10)
        @test eltype(q.frequencies) == T
        for (j, z) in enumerate(x)
            f = 3z + z^3/2
            ω = sqrt(f*tanh(z))
            @test q.linear_time[j] ≈ inv(ω)
            @test q.group_velocity[j] ≈ ((3 + 3z^2/2)*tanh(z) + f/cosh(z)^2)/(2ω)
        end
    end
end

@testset "Unusable spectra and incompatible estimates" begin
    s = (; wavenumbers = [1], frequencies = 1:3, density = [0 1 0])
    @test_throws "density" dispersion_ridge((; s..., density = [-1 0 1]))
    @test_throws "per frequency" spectral_broadening((; s..., density = [0 1]))
    @test_throws "equally spaced" dispersion_ridge((; s..., frequencies = [1, 2, 5]))
    @test_throws "method" dispersion_ridge(s; method = :wrong)
    @test_throws "method" spectral_broadening(s; method = :wrong)
    @test_throws "window" spectral_broadening(s; window = -1)
    @test_throws "width" bound_free_split(s; width = -1)
    @test_throws "harmonic" bound_free_split(s; harmonics = [1])
    @test_throws "total spectral power" bound_free_split((; s..., density = zeros(1, 3)))
    @test_throws "exactly one" turbulence_timescales(1)
    @test_throws "exactly one" turbulence_timescales(1; broadening = 1, energy_flux = 1)
    @test_throws "each wavenumber" turbulence_timescales(1; nonlinear_time = [1, 2])
    @test_throws "positive wavenumbers" turbulence_timescales([0]; energy_flux = 1)
    @test_throws "viscosity" turbulence_timescales([1]; energy_flux = 1, viscosity = -1)
    @test_throws "depth" turbulence_timescales([1]; energy_flux = 1, depth = 0)
    @test_throws "dispersion" turbulence_timescales([1]; broadening = 1, dispersion = x -> NaN)
end

@testset "Extreme scales, Nyquist weights and tiny shares" begin
    t_lo = turbulence_timescales(1e-150; regime = :capillary, gravity = 0, energy_flux = 1, box_length = 1.0)
    t_hi = turbulence_timescales(1e150; regime = :capillary, gravity = 0, energy_flux = 1, box_length = 1.0)
    @test t_lo.regime == [:strongly_nonlinear] && t_hi.regime == [:dissipative]
    @test all(isfinite, turbulence_timescales(1.0; action_flux = 1e200).nonlinear_time)
    @test all(isfinite, dispersion_ridge((; wavenumbers = [1e150], frequencies = 1:3, density = [1.0 2.0 1.0])).peak)
    s_lp = (; wavenumbers = [1.0], frequencies = 1:3, density = [1e-200 1e200 1e100])
    @test dispersion_ridge(s_lp; method = :logparabolic).peak[1] ≈ 2.3 rtol = 1e-12
    @test spectral_broadening((; s_lp..., density = [0.0 nextfloat(0.0) 0.0])).width[1] ≈ 1.0
    for d in (1e160, 1e-170)
        z = (; wavenumbers = [1.0], frequencies = [-d, 0.0, d], density = [1.0 2.0 1.0])
        @test spectral_broadening(z; method = :rms).width[1] ≈ d/sqrt(2) rtol = 1e-12
    end
    bf_tiny = bound_free_split((; wavenumbers = [1.0], frequencies = 1:3, density = [1.0 1e-20 0.0]);
                               dispersion = k -> 1.0, width = 0)
    @test bf_tiny.fractions.bound ≈ 1e-20 rtol = 1e-12
    z_big = (; wavenumbers = [1.0], frequencies = [1e150, 2e150, 3e150], density = [0.0 1e200 0.0], Δk = 1e-150)
    bf_big = bound_free_split(z_big; dispersion = identity)
    @test bf_big.free + bf_big.bound + bf_big.residual ≈ 1e200 rtol = 1e-12
    s_nyq = space_time_spectrum(repeat(transpose([1.0, -1, 1, -1]), 3, 1); taper = _ -> 1)
    @test s_nyq.nyquist === true && bound_free_split(s_nyq; dispersion = k -> π, width = 0).free ≈ 1.0
    s_rms = space_time_spectrum(repeat(transpose([2.0, -1, 0, -1]), 3, 1); taper = _ -> 1)
    @test spectral_broadening(s_rms; method = :rms).width[2] ≈ 0.9068996821171089 rtol = 1e-6
end
