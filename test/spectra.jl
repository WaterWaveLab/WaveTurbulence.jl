# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

rng = StableRNG(12)
hann(t) = sinpi(t)^2
# One segment, against the sums that define its density.
for m in (15, 16), taper in (hann, t -> 1.0, t -> 1 - (2t - 1)^2)
    v, dt = 3 .+ randn(rng, m), 0.25
    a = spectrum(v; dt, segment = m, taper)
    w = [taper(j/m) for j in 0:m-1]
    y = w .* (v .- sum(w .* v)/sum(w))
    @test a.frequencies ≈ [2π*j/(m*dt) for j in 1:m÷2]
    @test a.density ≈ [abs2(sum(y[k+1]*cispi(-2j*k/m) for k in 0:m-1)) for j in 1:m÷2] .* dt ./ (π*sum(abs2, w))
    # Parseval: the integral is the variance under the taper. The highest frequency of an even record has half a cell.
    cells = [2j == m ? 1/2 : 1 for j in 1:m÷2] .* a.frequencies[1]
    @test sum(a.density .* cells) ≈ sum(abs2, y)/sum(abs2, w)
    @test a.freedom ≈ 2
    @test a.error[end] ≈ a.density[end]*(iseven(m) ? sqrt(2) : 1)
end
# A pure Nyquist signal has no interior bins with which to estimate
# additional scatter. Its real coefficient has one degree per segment.
let a = spectrum(repeat([1., -1.], 32); taper = t -> 1.0, overlap = 0, segment = 16)
    @test a.freedom ≈ 8
    @test a.error[end] ≈ a.density[end]/sqrt(2)
end
# Spatial powers and the scatter of group means must not overflow
# before conversion to physical units.
let x = [Float32(cospi(i/4)*j) for i in 0:7, j in 1:5]
    s = wavenumber_spectrum(x; parts = 2)
    a, b = mean(abs2, 1:2)/2, mean(abs2, 3:5)/2
    @test s.error[1]^2 ≈ (2(a - s.density[1])^2 + 3(b - s.density[1])^2)/5 rtol = 1e-5
    f = space_time_spectrum(x)
    for factor in (1f-17, 1f18)
        scaled = wavenumber_spectrum(factor .* x; parts = 2)
        @test scaled.density / factor^2 ≈ s.density
        @test scaled.error / factor^2 ≈ s.error
        @test space_time_spectrum(factor .* x).density / factor^2 ≈ f.density
    end
end
# A taper with a vanishing sum must give the same temporal spectrum
# whether a gauge is read alone or repeated at every point in space.
let x = [0.0, 1, 2, -1, 3, 5, -4, 1], taper = t -> t < 0.5 ? 1.0 : -1.0
    a = spectrum(x; taper)
    b = space_time_spectrum(repeat(x', 5, 1); taper)
    @test all(isfinite, b.density)
    @test vec(sum(b.density; dims = 1)) ≈ a.density
    for scale in (1e-200, 1e200)
        @test spectrum(x; taper = t -> scale*taper(t)).density ≈ a.density
    end
    z = wavenumber_spectrum([1, -1, 1, -1])
    @test z.density[end]/2 ≈ 1
end
# A wave of amplitude A on a frequency of the segments has the variance A²/2.
s = spectrum(3cos.(2π*20/256 .* (0:2000)); segment = 256)
@test sum(s.density)*s.frequencies[1] ≈ 9/2
@test argmax(s.density) == 20
# Offset, scale and units of time.
x = randn(rng, 500)
a, b = spectrum(x), spectrum(7 .- 2x; dt = 0.1)
@test b.density ≈ 0.4a.density && b.frequencies ≈ 10a.frequencies && b.error ≈ 0.4a.error && b.freedom ≈ a.freedom

# Neither the unit of a record in short numbers nor segments that are all equal spoil the answer.
for unit in (1f-12, 1f12)
    s₁, s₂ = spectrum(Float32.(x)), spectrum(unit .* Float32.(x))
    @test s₂.density ./ unit^2 ≈ s₁.density && s₂.freedom ≈ s₁.freedom
end
@test all(isfinite, spectrum(repeat(Float32[0, 1, 0, -1], 250); segment = 100).error)

# The freedom that Welch found. Eight separate segments have 16 degrees. The periodograms of two segments that overlap
# by half have the correlation (11/32)² for the parabola, which he rounds to 1/9, 1/16 for the triangle and 1/36 for the
# taper of Hann.
freedom(taper, K) = 2/WT.mean_variance(WT.weights(Float64, taper, 4096), [1 + 2048k for k in 0:K-1])
for (taper, ρ) in ((t -> 1 - (2t - 1)^2, (11/32)^2), (t -> 1 - abs(2t - 1), 1/16), (hann, 1/36)), K in (1, 2, 9)
    @test freedom(taper, K) ≈ 2K/(1 + 2ρ*(K - 1)/K) rtol = 1e-5
end
@test 2/WT.mean_variance(ones(64), 1:64:449) ≈ 16
# White noise has the density σ²dt/π, and the periodograms of its segments scatter as they should.
runs = [spectrum(2randn(rng, 4096); dt = 0.5, segment = 256, overlap = 0) for _ in 1:200]
@test near([mean(s.density) for s in runs], 4*0.5/π)
@test abs(mean(s.freedom for s in runs) - 32) < 1
inside = [mean(abs.(s.density .- 2/π)[1:end-1] .< 1.96 .* s.error[1:end-1]) for s in runs]
println("the error of a density with 32 degrees of freedom holds the truth in ", mean(inside), " of all cases")
@test 0.9 < mean(inside) < 0.96
# A chi-square density with 32 degrees of freedom has this share within 1.96 of its own estimated errors.
@test near(inside, gamma_inc(16, 16/(1 - 1.96/4))[1] - gamma_inc(16, 16/(1 + 1.96/4))[1])
# Of the neighbours of a frequency the taper of Hann ties the next one by 4/9 and the second one by 1/36.
@test runs[1].independent ≈ 1/(1 + 2*(4/9 + 1/36))
@test spectrum(x; taper = t -> 1.0).independent ≈ 1

# Snapshots of known waves.
grid = (0:19) .* 0.4                                       # a length of 8
u = reduce(hcat, [2cos.(3π/4 .* grid .+ a) .+ sin.(π/4 .* grid) .+ 5 for a in (0.1, 2.0, 3.0)])
s = wavenumber_spectrum(u; length = 8)
@test s.wavenumbers ≈ (1:10) .* π/4
@test s.density .* π/4 ≈ [k == 1 ? 1/2 : k == 3 ? 2 : 0 for k in 1:10] atol = 1e-12
@test maximum(s.error) < 1e-12
z = wavenumber_spectrum(3cis.(-π/2 .* grid) .+ 1; length = 8)
@test z.wavenumbers ≈ (-10:9) .* π/4
@test z.density .* π/4 ≈ [k == -2 ? 9 : k == 0 ? 1 : 0 for k in -10:9] atol = 1e-12
@test all(isnan, z.error)
for n in (9, 10)
    v, c = randn(rng, n, 7), randn(rng, ComplexF64, n, 7)
    cells = [2k == n ? 1/2 : 1 for k in 1:n÷2]
    @test sum(wavenumber_spectrum(v).density .* cells) ≈ mean(var(y; corrected = false) for y in eachcol(v))
    @test sum(wavenumber_spectrum(c).density) ≈ mean(abs2, c)
end
# With independent snapshots the error is that of a mean, for as many parts as snapshots.
v = randn(rng, 32, 16)
each = reduce(hcat, wavenumber_spectrum(v[:, j]).density for j in 1:16)
@test wavenumber_spectrum(v).error ≈ vec(std(each; dims = 2)) ./ 4

# Waves in space and time. The wave cos(kx − ωt) stands at (k, ω), and at −k when it runs to the left.
x, t = 2π .* (0:15) ./ 16, 0.1 .* (0:1023)
Δω = 2π/(256*0.1)
right, left = [cos(3a - 8Δω*b) for a in x, b in t], [cos(3a + 8Δω*b) for a in x, b in t]
for (wave, k) in ((right, 3), (left, -3))
    e = space_time_spectrum(wave; dt = 0.1, segment = 256)
    @test e.wavenumbers == -8:7 && e.frequencies ≈ (1:128) .* Δω
    @test Tuple(argmax(e.density)) == (k + 9, 8)
    @test sum(e.density)*Δω ≈ 1/2
end
s = space_time_spectrum([2cis(-5a - 8Δω*b) for a in x, b in t]; dt = 0.1, segment = 256)
@test s.wavenumbers[argmax(s.density)[1]] == -5 && s.frequencies[argmax(s.density)[2]] ≈ 8Δω
@test sum(s.density)*Δω ≈ 4 && s.frequencies ≈ (-128:127) .* Δω
u = randn(rng, 6, 200)
s, w = space_time_spectrum(u; segment = 200), [hann(j/200) for j in 0:199]
centred = u .- (u*w) ./ sum(w)
@test sum(s.density[:, 1:end-1])*2π/200 + sum(s.density[:, end])*π/200 ≈ sum(abs2, centred .* w')/(6*sum(abs2, w))

# Power laws without scatter, a part of the points, and other units.
exact, law = [0.0; 1:50], [9.0; 3 .* (1:50) .^ -2.5]
for method in (:likelihood, :logarithms)
    f = power_law(exact, law; method)
    @test f.exponent ≈ -2.5 && f.amplitude ≈ 3 && f.points == 50 && f.scatter < 1e-10
    @test power_law(exact, law; from = 4, to = 9, method).points == 6
    noisy = law .* exp.(randn(StableRNG(3), 51) ./ 5)
    f, g = power_law(exact, noisy; method), power_law(2exact, 1e-6 .* noisy; method)
    @test g.exponent ≈ f.exponent && g.amplitude ≈ 1e-6*2^-f.exponent*f.amplitude && g.error ≈ f.error
end
# The likelihood is stationary at the answer, and a zero among the values does no harm.
for method in (:logarithms, :likelihood)
    # A positive ordinate smaller than eps times the peak still has a logarithm.
    local wide = power_law(10.0 .^ (0:8), 10.0 .^ (0:-4:-32); method)
    @test wide.exponent ≈ -4 && wide.amplitude ≈ 1 && wide.scatter < 1e-12
    local tiny = power_law([1.,2.,4.], [1.,2.,4.] .* 1e-315; method)
    @test tiny.exponent ≈ 1 && tiny.amplitude == 1e-315
end
# Equal and opposite log abscissas make the exponent a two-point log ratio.
@test power_law([0.5, 1., 2.], [1e250, 1., 1e-250]).exponent ≈ -250log(10)/log(2)
@test power_law([1., 2., 4.], [1., 0., 1.]).exponent ≈ 0 atol = 1e-14
y = [0.0; 5 .* (2:30) .^ -1.5 .* [-log(rand(rng)) for _ in 2:30]]
f = power_law(1:30, y)
r = y ./ (f.amplitude .* (1:30) .^ f.exponent)
@test abs(sum(r .- 1)) < 1e-8 && abs(sum((r .- 1) .* log.(1:30))) < 1e-8
# Least squares by the normal equations.
y = 5 .* (1:30) .^ -1.5 .* exp.(randn(rng, 30))
f, X = power_law(1:30, y; method = :logarithms), [ones(30) log.(1:30)]
c = X \ log.(y)
@test f.exponent ≈ c[2] && f.amplitude ≈ exp(c[1])
@test f.error ≈ sqrt(sum(abs2, log.(y) - X*c)/28*inv(X'*X)[2, 2]) && f.scatter ≈ sqrt(sum(abs2, log.(y) - X*c)/28)
# Regression checks: Float32 large-offset Welford stability, flat-line power_law, and pre-filter NaN refusal.
let x32 = Float32(1e8) .+ randn(StableRNG(12), Float32, 4096)
    s32 = spectrum(x32; segment = 256)
    @test all(isfinite, s32.density) && all(isfinite, s32.error) && all(>=(0), s32.error)
end
@test_throws ArgumentError spectrum(randn(StableRNG(12), 64); segment = 16, taper = t -> t == 0.5 ? 1.0 : 0.0)
@test abs(power_law(1:20, fill(1.0, 20)).exponent) < 1e-12
@test_throws ArgumentError power_law([1.0, 2.0, 3.0, 4.0], [NaN, 1.0, 2.0, 3.0]; from = 2.0)
# The errors hold the truth in 95 of 100 draws of chi-square values, and the scatter tells their freedom.
draw(ν) = [sum(abs2, randn(rng, ν))/ν/k^2 for k in 1:200]
for ν in (2, 20)
    fits = [power_law(1:200, draw(ν)) for _ in 1:500]
    @test likely(mean(abs(f.exponent + 2) < 1.96f.error for f in fits), 0.95, 500)
    @test near([f.exponent for f in fits], -2)
    @test abs(mean(f.scatter for f in fits)/sqrt(2/ν) - 1) < 0.03
end
# From an answer of spectrum it takes the positive frequencies and widens the error for the ties of the taper.
s = spectrum(randn(rng, 4096))
f, g = power_law(s; from = 0.1), power_law(s.frequencies, s.density; from = 0.1)
@test f.exponent == g.exponent && f.error ≈ g.error/sqrt(s.independent)
f = power_law(wavenumber_spectrum(cis.(randn(rng, 64)) ./ 3))
@test f.points == 31
# Regression checks: opposite-sign extreme scaling, all-zero snapshot fallback, and nyquist flag.
let v = [9e307, -9e307, 0.0, 0.0]
    @test all(isfinite, spectrum(v; dt = 3e-308, taper = _ -> 1).density)
    st = space_time_spectrum(repeat(transpose(v), 4, 1); dt = 3e-308, taper = _ -> 1)
    @test all(isfinite, st.density) && st.nyquist === true
end
let ws_big = wavenumber_spectrum([1e308, 0.0, 0.0, 0.0]; length = 1e-307).density
    @test all(isfinite, ws_big) && any(>(0), ws_big)
end
let ws2 = wavenumber_spectrum(hcat(zeros(4), [1e-200, 0.0, 0.0, 0.0]); length = 1e150).density,
    ws1 = wavenumber_spectrum([1e-200, 0.0, 0.0, 0.0]; length = 1e150).density
    @test ws2 ≈ ws1 ./ 2
end
