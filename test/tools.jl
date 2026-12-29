# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, LinearAlgebra, Random, Statistics, SpecialFunctions, StableRNGs, WaveTurbulence
const WT = WaveTurbulence

# The integral of f from a to b, or to infinity, by the double exponential rule.
function integral(f, a, b; h = 1/32)
    total = 0.0
    for j in -round(Int, 5/h):round(Int, 5/h)
        u, du = π/2*sinh(j*h), π/2*cosh(j*h)
        t, dt = isinf(b) ? (a + exp(u), exp(u)*du) : (a + (b - a)/(1 + exp(-2u)), (b - a)/2*sech(u)^2*du)
        a < t < b && dt > 0 && (total += f(t)*dt*h)
    end
    return total
end

# The greatest distance between the distribution of a sample and the function F, and the distance that independent
# draws from F exceed once in ten million samples (Dvoretzky, Kiefer and Wolfowitz with the constant of Massart).
function distance(sample, F)
    s, n = sort(sample), length(sample)
    return maximum(i -> (p = F(s[i]); max(i/n - p, p - (i - 1)/n)), 1:n)
end
farthest(n) = sqrt(log(2e7)/(2n))

# Whether a mean of draws lies within five of its standard errors of the truth.
near(draws, truth) = abs(mean(draws) - truth) < 5std(draws)/sqrt(length(draws))
# Whether a share of n independent trials lies within five standard deviations of the probability p.
likely(share, p, n) = abs(share - p) < 5sqrt(p*(1 - p)/n)
