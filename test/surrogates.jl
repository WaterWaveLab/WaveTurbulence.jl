# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The discrete Fourier transform by its definition.
slow_transform(x) = [sum(x[j+1]*cispi(-2*mod(j*k, length(x))/length(x)) for j in 0:length(x)-1) for k in 0:length(x)-1]
rng = StableRNG(11)
for n in (3, 4, 9, 64, 101)
    v = 5 .+ randn(rng, n) .^ 3
    y = surrogate(v; rng)
    @test abs.(slow_transform(y)) ≈ abs.(slow_transform(v))
    @test sum(y) ≈ sum(v) && y != v
    for kind in (:shuffled, :adjusted, :iterated)
        @test sort(surrogate(v; kind, rng)) == sort(v)
    end
end
# New phases are uniform and independent of the old ones.
x = randn(rng, 32)
turns = [angle(slow_transform(surrogate(x; rng))[6]/slow_transform(x)[6])/2π + 1/2 for _ in 1:2000]
@test distance(turns, identity) < farthest(2000)
# The value at the highest frequency of an even record is real and keeps or changes its sign.
signs = [sign(sum(surrogate(x; rng) .* (-1) .^ (0:31))/sum(x .* (-1) .^ (0:31))) for _ in 1:2000]
@test likely(mean(signs .== 1), 0.5, 2000)
# Shuffling makes every order equally likely.
orders = [sortperm(surrogate([1.0, 2, 3]; kind = :shuffled, rng)) for _ in 1:6000]
@test all(likely(count(==(o), orders)/6000, 1/6, 6000) for o in unique(orders)) && length(unique(orders)) == 6

# The iterated kind comes nearer to the periodogram than the adjusted one, whose own error is known to be too white.
x = cumsum(randn(rng, 2048))
x = exp.((x .- range(0, last(x); length = 2048)) ./ 20)
gap(kind; o...) = (P = abs.(slow_transform(x)); norm(abs.(slow_transform(surrogate(x; kind, rng, o...))) .- P)/norm(P))
average(kind; o...) = mean(gap(kind; o...) for _ in 1:20)
adjusted, iterated = average(:adjusted), average(:iterated)
println("relative distance of the spectra: adjusted ", adjusted, ", iterated ", iterated)
@test average(:iterated; iterations = 10) < iterated < average(:iterated; iterations = 1) < adjusted
# Equal values do not come out in the order in which they stood.
steps = [1.0, 1, 1, 1, 2, 2, 2, 2]
@test length(unique(surrogate(steps; kind = :adjusted, rng) for _ in 1:100)) > 10

# Places and probabilities counted by hand.
r = comparison_rank(3.5, [1, 2, 3, 4, 5, 6, 7, 8, 9])
@test r.rank == 4 && r.p == 8/10
@test comparison_rank(3.5, 1:9; side = :larger).p == 7/10
@test comparison_rank(3.5, 1:9; side = :smaller).p == 4/10
@test comparison_rank(5, fill(5, 9)).p == 1
@test comparison_rank(10, 1:19; side = :larger).p == 11/20
@test comparison_rank(20, 1:39).p == 1 && comparison_rank(0, 1:39).p == 2/40
# A Gaussian record that repeats itself is one more of its surrogates with new phases, whatever the statistic.
skewness(x) = mean((x .- mean(x)) .^ 3)
sea(n) = gaussian_signal(ω -> exp(-2(ω - 1)^2), n; dt = 0.5, rng)
p = [comparison_rank(skewness, sea(256); trials = 19, rng).p for _ in 1:400]
@test likely(mean(p .<= 0.1), 0.1, 400)
# A steep crest and a flat trough betray a wave that is no linear sea, and no order of the values alone.
x = sea(2000)
x .+= 0.3 .* x .^ 2
@test comparison_rank(skewness, x; trials = 39, rng, side = :larger).p == 1/40
@test comparison_rank(y -> skewness(sort(y)), x; trials = 39, rng, kind = :shuffled).p == 1

# The best part of a record, against a search over all pairs of ends with the rule written out.
function mismatch(x, i, j)
    slope = x[j] - x[j-1]
    return ((x[j] + slope - x[i])^2 + (x[i+1] - x[i] - slope)^2)/sum(abs2, x[i:j] .- mean(x[i:j]))
end
for keep in (0.5, 0.9)
    v = 100 .+ cumsum(randn(rng, 90))
    m = matched_ends(v; keep)
    least = ceil(Int, keep*90)
    best = minimum(mismatch(v, i, j) for i in 1:90-least+1 for j in i+least-1:90)
    @test m.mismatch ≈ best && mismatch(v, first(m.range), last(m.range)) ≈ best && length(m.range) >= least
end
# A wave is cut at whole periods, to within the two samples by which a crest can be prolonged without a change of slope.
for phase in 0:0.17:1
    wave = [cospi(2k/50 + phase) for k in 0:236]
    m = matched_ends(wave; keep = 0.8)
    @test abs(length(m.range) - 200) <= 2 && m.mismatch < 1e-6
    @test matched_ends(wave; keep = 1).range == 1:237
end

# A common change of units cannot alter a dimensionless mismatch.
for unit in (1e-250, 1e250)
    @test matched_ends(unit .* (1:10)).mismatch ≈ matched_ends(collect(1:10)).mismatch
    @test isfinite(only(log_density(unit .* [1, 2]; bins = 1).centres))
end
# Regression checks: extreme-magnitude surrogates and constant sub-windows in matched_ends.
for unit in (1e-200, 1e200)
    v = unit .* sin.(0.3 .* (1:64))
    for kind in (:phases, :iterated)
        y = surrogate(v; kind, rng = StableRNG(11))
        @test all(isfinite, y)
    end
end
let flat_tail = [sin.(0.4 .* (1:20)); fill(0.0, 40)]
    m = matched_ends(flat_tail; keep = 0.5)
    @test isfinite(m.mismatch) && !allequal(flat_tail[m.range])
end
let x_ext = [1e308, -1e308, zeros(6)...]
    @test all(isfinite, surrogate(x_ext; kind = :phases, rng = StableRNG(14)))
    @test isfinite(matched_ends(repeat(x_ext, 3)).mismatch)
end
