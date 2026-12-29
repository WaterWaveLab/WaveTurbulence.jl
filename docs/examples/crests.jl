# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaveTurbulence, Random
let
    rng = Xoshiro(2026)
    G(ω) = 4exp(-50(ω - 1)^2)
    g = gaussian_signal(G, 20_000; dt = 0.5, rng)
    x = g .+ 0.1 .* g.^2
    function skew(y)
        z = y .- sum(y)/length(y)
        sum(z.^3)*sqrt(length(z))/sum(abs2, z)^1.5
    end
    y = surrogate(x; rng = copy(rng))
    r = comparison_rank(skew, x; trials = 39, side = :larger, rng)
    @assert skew(y) == first(r.others)
    println((rank = r.rank, p = r.p))
    (; x, y, r)
end;
