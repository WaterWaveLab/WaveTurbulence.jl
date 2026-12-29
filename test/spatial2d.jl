# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using GenericFFT, DoubleFloats

@testset "Radial Parseval identity and uncertainty" begin
    rng = StableRNG(53)
    for (nx, ny) in ((7, 9), (8, 6), (5, 8)), nt in (1, 7), real_field in (true, false)
        u = 4 .+ randn(rng, nx, ny, nt)
        real_field || (u = complex.(u, randn(rng, nx, ny, nt)))
        field = nt == 1 ? u[:, :, 1] : u
        target = mean(real_field ? var(v; corrected = false) : mean(abs2, v) for v in eachslice(u; dims = 3))
        for bins in (nothing, 3, 0:2:20)
            s = isotropic_spectrum(field; bins, length = (π, 6π), parts = 3)
            @test sum(s.density)*s.Δk ≈ target rtol = 5e-14
            @test sum(s.counts) == nx*ny - real_field
            @test all(0 .<= s.anisotropy .<= 1)
            @test nt == 1 ? all(isnan, s.error) : all(isfinite, s.error)
        end
    end
    v = [r*cospi((3i+4j)/8) for i in 0:15, j in 0:15, r in 1:5]
    s = isotropic_spectrum(v; parts = 2)
    i = argmax(s.density)
    @test s.wavenumbers[i] == 5 && s.counts[i] > 4
    @test s.density[i] ≈ 5.5 && s.anisotropy[i] ≈ 1
    a, b = mean(abs2, 1:2)/2, mean(abs2, 3:5)/2
    @test s.error[i]^2 ≈ (2(a-5.5)^2 + 3(b-5.5)^2)/5
    @test iszero(sum(isotropic_spectrum(ones(7, 8)).density))
    c = isotropic_spectrum(fill(3 + 4im, 7, 8))
    @test first(c.wavenumbers) == 0 && first(c.density) ≈ 25
    # An even grid has a single Nyquist mode along either axis.
    a = isotropic_spectrum([(-1)^(i+j) for i in 0:7, j in 0:5])
    @test sum(a.density) ≈ 1 && a.wavenumbers[argmax(a.density)] == 5
    z = Float32.(rand(rng, -10:10, 7, 8, 16))
    shifted = z .+ 10_000_000f0
    fixed = copy(shifted)
    @test isotropic_spectrum(shifted).density ≈ isotropic_spectrum(z).density rtol = 1e-5
    @test space_time_spectrum_2d(shifted).density ≈ space_time_spectrum_2d(z).density rtol = 1e-5
    @test fixed == shifted
end

@testset "A directed ray, an unoriented axis and orthogonal crossing seas" begin
    u = [cispi((i + j)/8) for i in 0:15, j in 0:15]
    v = [cispi(-3j/8) for i in 0:15, j in 0:15]
    d = directional_distribution(u .+ 2v; angles = 8)
    @test sum(d.density)*d.Δθ ≈ 1 && d.density[7]*d.Δθ ≈ 4/5
    @test d.R1 ≈ abs(cispi(0.25) - 4im)/5
    @test d.R2 ≈ abs(im - 4)/5
    @test d.mean_direction ≈ mod2pi(angle(cispi(0.25) - 4im))
    @test d.spread ≈ sqrt(2(1 - d.R1))
    ray = directional_distribution(u .+ 2v; k_range = (1, 2))
    @test ray.R1 ≈ 1 && ray.mean_direction ≈ π/4
    axis = directional_distribution(real(u); angles = 8)
    @test axis.R1 == 0 && axis.R2 ≈ 1
    @test axis.mean_direction ≈ π/4 && axis.spread < 2e-8
    @test axis.density[1:4] ≈ axis.density[5:8]
    both = [cospi(i/8) + cospi(j/8) for i in 0:15, j in 0:15]
    crossing = directional_distribution(both)
    @test crossing.anisotropy < 1e-14 && isnan(crossing.mean_direction)
    @test first(isotropic_spectrum(both).anisotropy) < 1e-14
    nyquist = directional_distribution([(-1)^i for i in 0:7, j in 0:7])
    @test nyquist.R1 == 0 && nyquist.R2 ≈ 1
    @test nyquist.density[1] ≈ nyquist.density[19]
end

@testset "Time sign, radial summation and weighted Parseval identity" begin
    u = [2cispi((3i + 4j - 2t)/8) for i in 0:15, j in 0:15, t in 0:15]
    for v in (u, conj.(u), real(u))
        s = space_time_spectrum_2d(v; dt = π/8, taper = x -> 1)
        i, j = Tuple(argmax(s.density))
        @test s.wavenumbers[i] == 5
        @test s.frequencies[j] == (v == conj.(u) ? -2 : 2)
        @test s.density[i, j] ≈ (eltype(v) <: Real ? 2 : 4)
    end
    # A movie with no transverse dependence must fold the signed 1D
    # spectrum without changing the angular-frequency normalisation.
    rng = StableRNG(76)
    for m in (9, 10), real_field in (true, false)
        a = randn(rng, 7, 2m)
        real_field || (a = complex.(a, randn(rng, size(a))))
        u = repeat(reshape(a, 7, 1, :), 1, 5, 1)
        r = space_time_spectrum(a; dt = 0.5, segment = m, overlap = 0)
        s = space_time_spectrum_2d(u; dt = 0.5, segment = m, overlap = 0)
        @test s.frequencies ≈ r.frequencies
        for (i, k) in pairs(s.wavenumbers)
            @test s.density[i, :] ≈ vec(sum(r.density[abs.(r.wavenumbers) .== k, :]; dims = 1)) atol = 1e-14
        end
        @test s.nyquist == (real_field && iseven(m))
    end
    for m in (7, 8), real_field in (true, false), taper in (t -> 1, t -> sinpi(t)^2, t -> sinpi(2t))
        v = 3 .+ randn(rng, 6, 5, 3m)
        real_field || (v = complex.(v, randn(rng, size(v))))
        s = space_time_spectrum_2d(v; segment = m, dt = 0.4, overlap = 0, taper,
                                   length = (7, 11), bins = 9)
        w = taper.((0:m-1) ./ m)
        truth = mean(1:3) do r
            mean(CartesianIndices((6, 5))) do I
                x = v[I, (r-1)*m+1:r*m]
                real_field && (x .-= abs(sum(w)) < 1e-10 ? mean(x) : dot(x, w)/sum(w))
                y = w .* x
                real_field && (y .-= mean(y))
                sum(abs2, y)/sum(abs2, w)
            end
        end
        power = sum(s.density) - (s.nyquist ? sum(s.density[:, end])/2 : 0)
        @test power*s.Δω*s.Δk ≈ truth rtol = 1e-13
        split = bound_free_split(s)
        @test split.free + split.bound + split.residual ≈ truth
    end
end

@testset "Conservative circular flux, precision and messages" begin
    x, y, t = [0, 1, -1], [0, 1], [-6 1; 1 2; 1 1]
    X, Y = repeat(x, 1, 2), repeat(y', 3, 1)
    for s in (cumulative_flux_2d(x, y, t), cumulative_flux_2d(x, y, vec(t)),
              cumulative_flux_2d(vec(X), vec(Y), vec(t)), cumulative_flux_2d(X, Y, t))
        @test s.wavenumbers ≈ [0, 1, sqrt(2)]
        @test s.flux == [6, 3, 0]
    end
    @test last(cumulative_flux_2d(x, y, t .+ 1).flux) ≈ -6
    for T in (Float32, Float64, Double64, BigFloat)
        u = T[(-1)^(i+j+r) for i in 1:4, j in 1:4, r in 1:8]
        for factor in T[1, 1e-17, 1e17]
            s = isotropic_spectrum(u .* factor)
            movie = space_time_spectrum_2d(u .* factor; dt = T(π)/4, taper = x -> 1)
            @test eltype(s.density) == eltype(movie.density) == T
            @test s.Δk == movie.Δk == one(T)
            @test sum(s.density)*s.Δk ≈ factor^2
            @test sum(movie.density)*movie.Δω*movie.Δk/2 ≈ factor^2
        end
        @test directional_distribution(u).R2 isa T
        @test eltype(cumulative_flux_2d(T.(x), T.(y), T.(t)).flux) == T
    end
    @test_throws "size" isotropic_spectrum(ones(9))
    @test_throws "bins" isotropic_spectrum(ones(4, 8); bins = 0)
    @test_throws "edges" isotropic_spectrum(ones(4, 8); bins = 0:2)
    @test_throws "Lx" isotropic_spectrum(ones(4, 8); length = (-1, 1))
    @test_throws "NaN" isotropic_spectrum(fill(NaN, 4, 3))
    @test_throws "no directional power" directional_distribution(ones(4, 8))
    @test_throws "k_range" directional_distribution(ones(4, 8); k_range = (5, 1))
    @test_throws "angles" directional_distribution(ones(4, 8); angles = 1)
    @test_throws "four snapshots" space_time_spectrum_2d(ones(4, 5))
    @test_throws "dt" space_time_spectrum_2d(ones(4, 4, 8); dt = -1)
    @test_throws "length" isotropic_spectrum(ones(Float32, 4, 4); length = (nextfloat(0f0), 1))
    @test_throws "overlap" space_time_spectrum_2d(ones(4, 4, 8); overlap = 1)
    @test_throws "transfer" cumulative_flux_2d(x, y, transpose(t))
    @test_throws "NaN" cumulative_flux_2d(x, [Inf, 1], t)
    # Per-shell scaling, extreme dt normalization, and cross-shell compensation in 2D.
    z2 = zeros(ComplexF64, 2, 2, 2)
    z2[:, :, 1] .= 1e150
    z2[1, 1, 2] = 1e-50
    @test isotropic_spectrum(z2).density[2] ≈ 3e-100/32 rtol = 1e-12
    @test isfinite(directional_distribution(z2).R2)
    Y_tiny = repeat(reshape([1.0, -1, 1, -1], 1, 1, 4), 2, 2, 1)
    s_tiny = space_time_spectrum_2d(Y_tiny; taper = _ -> 1, dt = 3e-308)
    @test s_tiny.density[1, end]*s_tiny.Δω/2 ≈ 1.0 rtol = 1e-12
    @test cumulative_flux_2d([1, 1, 2], [0, 0, 0], [1e20, 1.0, -1e20]).flux[end] == -1.0
    @test_throws ArgumentError cumulative_flux_2d([2^53, 2^53 + 1], [0, 0], [1, -1])
end
