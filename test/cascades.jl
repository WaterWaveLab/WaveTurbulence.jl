# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

rng = StableRNG(15)
# A flux of known values, −j² below the waves of length five and a direct one of 3 above them, and the rates it leaves.
flux = [-1.0, -4, -9, -16, 0, 3, 3, 3, 0]
rates = -diff([0; flux])
place = shuffle(rng, 1:18)
k, transfer = [1:9; -1:-1:-9][place], ([rates; rates] ./ 2)[place]
f = cumulative_flux(k, transfer)
@test f.wavenumbers == 1:9 && f.flux == flux
@test cumulative_flux(0.1 .* k, 2 .* transfer).flux ≈ 2flux
# A matrix of waves in the plane, and the mean wave.
plane = [hypot(a, b) for a in -3:3, b in -3:3]
g = cumulative_flux(plane, fill(-1, 7, 7))
@test g.wavenumbers ≈ sort(unique(plane)) && g.flux[1] == 1 && g.flux[end] == 49
@test g.flux == [count(<=(κ), plane) for κ in g.wavenumbers]

losses = rand(rng, 0:9, 41)
s = cascade_split(-20:20, losses; at = 7.5)
@test s.long == sum(losses[21+j] + losses[21-j] for j in 1:7)
@test s.short == sum(losses[21+j] + losses[21-j] for j in 8:20) && s.mean == losses[21]
@test sum(s) == sum(losses)

# In the fourth sector of Zakharov et al. (2001), p. 579, the equilibrium
# n(ω) = 1/ω cancels pointwise. The printed second term violates this.
# Take α = 1/2, β = 1 here (−1 in the paper) and the fixed frequency one.
for u in (1//5, 1//2, 3//4)
    H, D = 1+u, 1+u+u^2
    a, b, c = D/(u*H), 1/H, 1/u
    @test a+b == c+1 && a^2-b^2 == c^2+1
    bracket(x) = (1/(a*b*c) + 1/(a*x) - 1/(b*c) - 1/(a*c))/u
    @test iszero(bracket(b))
    @test bracket(c) == -H/D
end

# The rate of change of a power law n = ω^(−γ) by resonant sets of four waves in one dimension, for ω = |k|^α and the
# factor |k|^(−β/4) of each wave. Resonance asks for ω₁ + ω₂ = ω₃ + ω₄ and k₁ + k₂ = k₃ + k₄. One of the waves runs
# against the three others. In units of the largest frequency the four are 1, N, A and B with 1 + N = A + B and
# 1 − N^a = A^a + B^a, a = 1/α. The integral over all sets runs over N, and the fixed wave plays each of the four roles.
# For small N the frequencies N and B differ by N^a alone, so that the numbers need many digits.
setprecision(BigFloat, 320) do
    bisect(f, lo, hi) = (for _ in 1:330; m = (lo + hi)/2; f(m) > 0 ? (lo = m) : (hi = m); end; (lo + hi)/2)
    function rate(α, β, γs)
        a, h = 1/α, big(1)/8
        X = bisect(N -> 1 - 2((1 + N)/2)^a - N^a, big(0.0), big(1.0))
        total = zeros(BigFloat, length(γs))
        for j in -48:48
            q = big(π)/2*sinh(j*h)
            N, dN = X/(1 + exp(-2q)), X*big(π)/4*cosh(j*h)/cosh(q)^2*h
            min(N, X - N, dN) < 1e-28 && continue
            B = bisect(B -> (1 + N - B)^a + B^a - 1 + N^a, big(0.0), (1 + N)/2)
            A = 1 + N - B
            dA = (N^(a - 1) + B^(a - 1))/(B^(a - 1) - A^(a - 1))
            ω, dω, direction = (big(1), N, A, B), (big(0), big(1), dA, 1 - dA), (1, -1, 1, 1)
            for (one, two, three, four) in ((1, 2, 3, 4), (2, 1, 3, 4), (3, 4, 1, 2), (4, 3, 1, 2))
                w = ω ./ ω[one]                          # the fixed wave has the frequency one
                slope(i) = direction[i]*w[i]^(a - 1)
                measure = abs((dω[two]*ω[one] - ω[two]*dω[one])/ω[one]^2/(slope(three) - slope(four)))
                weight = (w[two]*w[three]*w[four])^((1 - β/2)*a - 1)*measure*dN
                for (c, γ) in enumerate(γs)
                    n = w .^ -γ
                    total[c] += weight*(n[two]*n[three]*n[four] + n[three]*n[four] - n[two]*n[three] - n[two]*n[four])
                end
            end
        end
        return total
    end
    # The rate vanishes on both slopes. Its change with γ has the sign of the flux there: the action goes to the long
    # waves and the energy to the short ones exactly when the library says so.
    for α in (big(1)/3, big(1)/2, big(2)/3), β in (-1//2, 0, 1//2, 1, 7//4)
        s, δ = cascade_slopes(α, β), big"1e-6"
        action, energy = -s.action/α, -s.energy/α
        r = rate(α, big(β), [action, energy, action + δ, action - δ, energy + δ, energy - δ, action + 1//10])
        @test abs(r[1]) < 1e-9*abs(r[7]) && abs(r[2]) < 1e-9*abs(r[7])
        @test (r[3] < r[4] && r[5] > r[6]) == s.possible
    end
end
@test cascade_slopes(0.5, 0.0) == (; action = -5/6, energy = -1.0, possible = true)
@test !cascade_slopes(1//2, 1).possible && !cascade_slopes(1//2, 6).possible && !cascade_slopes(0.5, -4.5).possible
for α in (1//3, 1//2, 2//3, 15//16)
    for edge in (4α - 6, 3//2 - 2α, 3//2, 9 - 8α)
        @test !cascade_slopes(α, edge).possible
    end
end
let α = 2//3, edge = 3//2 - 2α, δ = 1//big(10)^30
    @test cascade_slopes(α, edge-δ).possible
    @test !cascade_slopes(α, edge+δ).possible
end
# Regression checks: cross-shell compensation, huge spans, typemin(Int), and collision guard.
@test cumulative_flux([1, 2, 3], [1e16, 1.0, -1e16]).flux[end] == -1.0
@test cumulative_flux([1, 1, 2], [1e20, 1.0, -1e20]).flux[end] == -1.0
@test cumulative_flux(1:3, [1e308, 1e-100, -1e308]).flux[end] == -1e-100
@test all(>=(0), cumulative_flux([typemin(Int), 0, 1], [1.0, 2, 3]).wavenumbers)
@test_throws ArgumentError cumulative_flux([2^53, 2^53 + 1], [1, 2])
@test !signbit(cumulative_flux([1, 2], [1.0, -1.0]).flux[end])
@test isfinite(cascade_slopes(0.5, 1e308).action) && !cascade_slopes(0.5, 1e308).possible
