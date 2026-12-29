# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Crossings, samples and declustering" begin
# A record of straight lines has crossings at known places.
x = [2.0, 0, 4, 0, 0, 1, 2, 0, 8, 6, 0]
w = waiting_times(x, 1; dt = 0.5)
@test w.times ≈ [1 + 1/4, 5, 7 + 1/8] ./ 2
@test w.waits ≈ [3.75, 2.125] ./ 2
@test w.sizes == [1, 1, 1]
@test w.before ≈ 0.625 && w.after ≈ (10 - 7.125)/2 && w.duration == 5
@test w.before + sum(w.waits) + w.after ≈ w.duration
# Scaling the trace and the threshold together must preserve the crossing.
for T in (Float32, Float64)
    a = floatmax(T)
    @test waiting_times([-a, a], 0).times == T[1/2]
    high = waiting_times([-a, a], a/2)
    @test high.before ≈ T(3/4) && high.after ≈ T(1/4)
end
# The first sample counts as an event above the level, although nothing has crossed it.
s = waiting_times(x, 1; event = :sample)
@test s.times == [0, 2, 6, 8, 9] && s.waits == [2, 4, 2, 1] && s.before == 0 && s.after == 1
# Events at 0, 2, 6, 8 and 9 join when they follow within the given time.
g = waiting_times(x, 1; event = :sample, together = 2)
@test g.times == [0, 6] && g.sizes == [2, 3] && g.waits == [6] && g.after == 4
# Samples 9 and 10 prolong the third group. Its wait still starts at 8.
trace = [0, 2, 0, 0, 2, 0, 0, 0, 2, 2, 2, 0, 0]
grouped = waiting_times(trace, 1; event = :sample, together = 1)
@test grouped.times == [1, 4, 8] && grouped.sizes == [1, 1, 3]
@test grouped.before + sum(grouped.waits) + grouped.after == grouped.duration == 12
@test survival_curve(grouped).at_risk == [3, 2]
@test survival_curve(grouped).survival ≈ [2/3, 1/3]
@test fit_waits(grouped, :exponential).parameters.τ ≈ 11/2
for event in (:sample, :crossing)
    group = waiting_times([0, 4, 0, 2, 0], 1; dt = 0.5, event, together = 1.25)
    @test group.sizes == [2] && isempty(group.waits)
    @test group.before + group.after == group.duration == 2
end
@test waiting_times(x, 1; event = :sample, together = 1).sizes == [1, 1, 1, 2]
none = waiting_times(x, 10)
@test isempty(none.times) && isempty(none.waits) && isnothing(none.before) && isnothing(none.after)
@test sprint(show, none) == "WaitingTimes: 0 crossings of 10.0 in 0 groups, duration 10.0"
# A late event keeps the digits of an early one. The jump from zero to the first value adds one event.
far = waiting_times([zeros(10^6); x], 1; dt = 0.1)
@test far.waits[2:end] ≈ waiting_times(x, 1; dt = 0.1).waits rtol = 1e-14
end

@testset "Kac recurrence and Rice crossing rate" begin
# The lemma of Kac. The mean wait between values above a level is the inverse of their probability. For independent
# values the waits are geometric, with the variance (1 − p)/p².
rng, p = StableRNG(4), 0.2
w = waiting_times(rand(rng, 200_000), 1 - p; event = :sample)
@test abs(mean(w.waits) - 1/p) < 5sqrt((1 - p)/p^2/length(w.waits))
c = survival_curve(w)
@test maximum(abs(S - (1 - p)^t) for (t, S) in zip(c.times, c.survival)) < farthest(length(w.waits))
# The same lemma for a sea, whose values are far from independent. The scatter of 300 records gives the error.
density(ω) = exp(-2(ω - 1)^2)
shares = [(w = waiting_times(gaussian_signal(density, 2000; dt = 0.5, rng), 1; event = :sample);
           (length(w.times) - 1)/sum(w.waits)) for _ in 1:300]
Δω = 2π/1000
C(t) = sum(density(j*Δω)*Δω*cos(j*Δω*t) for j in 1:1000)
@test near(shares, erfc(1/sqrt(2C(0)))/2)
# Rice's rate for samples. Two normal values of correlation ρ lie on both sides of zero, the lower one first, with the
# probability arccos(ρ)/2π.
rates = [length(waiting_times(gaussian_signal(density, 2000; dt = 0.5, rng), 0).times)/1999 for _ in 1:300]
@test near(rates, acos(C(0.5)/C(0))/2π)
end

@testset "Kaplan-Meier survival curve" begin
# The months of remission of 21 patients (Freireich and others, 1963), a standard example with printed answers.
r = survival_curve([6, 6, 6, 7, 10, 13, 16, 22, 23]; unfinished = [6, 9, 10, 11, 17, 19, 20, 25, 32, 32, 34, 35])
@test r.times == [6, 7, 10, 13, 16, 22, 23]
@test r.at_risk == [21, 17, 15, 12, 11, 7, 6]
@test r.survival ≈ cumprod([18//21, 16//17, 14//15, 11//12, 10//11, 6//7, 5//6])
@test round.(r.survival; digits = 3) == [0.857, 0.807, 0.753, 0.690, 0.627, 0.538, 0.448]
@test round.(r.error; digits = 4) == [0.0764, 0.0869, 0.0963, 0.1068, 0.1141, 0.1282, 0.1346]
# Without unfinished waits the curve is the share of longer waits, and the error that of a share.
r = survival_curve([1, 2, 2, 5])
@test r.survival ≈ [3/4, 1/4, 0] && r.error[1:2] ≈ [sqrt(3/64), sqrt(3/64)] && isnan(r.error[3])
# Waits of an exponential law that end unseen after random times. Leaving them out would give the rate 1/τ + 1/2.
rng = StableRNG(5)
times, cuts = [-log(rand(rng)) for _ in 1:20_000], [-2log(rand(rng)) for _ in 1:20_000]
seen = times .<= cuts
r = survival_curve(times[seen]; unfinished = cuts[.!seen])
i = searchsortedlast(r.times, 1.0)
@test abs(r.survival[i] - exp(-1)) < 5r.error[i]
end

@testset "Logarithmic density bins and edge-case precision" begin
rng = StableRNG(5)
# A density on logarithmic bins. The counts of an exponential law in given bins follow a chi-square law.
t = [-3log(rand(rng)) for _ in 1:50_000]
h = log_density(t; bins = 25)
@test sum(h.counts) == length(t)
@test sum(h.density .* (last.(h.edges) .- first.(h.edges))) ≈ 1
expected = [length(t)*(exp(-a/3) - exp(-b/3)) for (a, b) in h.edges]
enough = expected .> 5
@test sum(abs2.(h.counts .- expected)[enough] ./ expected[enough]) < count(enough) + 5sqrt(2count(enough))
@test all(a < c < b for ((a, b), c) in zip(h.edges, h.centres))
# Whole numbers in bins as wide as the numbers that they can hold.
k = [1 + floor(Int, log(rand(rng))/log(0.9)) for _ in 1:50_000]
h = log_density(k .* 0.25; bins = 20, step = 0.25)
expected = [length(k)*(0.9^(a/0.25 - 0.5) - 0.9^(b/0.25 - 0.5)) for (a, b) in h.edges]
@test all(isinteger(a/0.25 + 0.5) for (a, _) in h.edges)
@test sum(abs2.(h.counts .- expected)[expected .> 5] ./ expected[expected .> 5]) < 20 + 5sqrt(40)
# Regression checks: empty events (Julia 1.10), extreme-integer crossings, and strict log_density bins.
for e in (:crossing, :sample)
    w0 = waiting_times(zeros(3), 1; event = e)
    @test isempty(w0.times) && isempty(w0.waits) && w0.times isa Vector{Float64}
end
let wt_ext = waiting_times([typemin(Int), typemax(Int)], 0)
    @test length(wt_ext.times) == 1 && 0 < wt_ext.times[1] < 1
end
let big_int = 2^53
    @test length(waiting_times([big_int, big_int + 2], big_int + 1).times) == 1
    @test waiting_times([big_int, big_int + 1], Float64(big_int)).times == [0.0]
    @test_throws ArgumentError survival_curve([big_int, big_int + 1])
    @test isempty(waiting_times(Float32[1, 2, 1], nextfloat(2.0f0)).times)
end
let hd = log_density([1e-300, 1e300]; bins = 2)
    @test sum(hd.counts) == 2 && all(isfinite, hd.centres)
end
let hf = log_density(Float32[2^25, 2^25 + 4]; step = 1)
    @test all(isfinite, hf.density) && hf.density[1] == 0.25f0
end
let ht = log_density([1e100, nextfloat(1e100)])
    @test all(isfinite, ht.centres) && ht.centres[1] <= nextfloat(1e100)
end
end
