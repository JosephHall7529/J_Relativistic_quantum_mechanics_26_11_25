module PacketLab
export packet, gaussian_density

"""Free minimum-uncertainty packet centred at zero. σ is the initial position standard deviation."""
function packet(xs, t; p0=1.5, σ=2.0, relativistic=false, modes=241)
    σ > 0 && modes >= 3 || throw(ArgumentError("Require σ > 0 and at least three modes"))
    dp = 8 / (σ * (modes-1))
    ps = range(p0-4/σ, p0+4/σ; length=modes)
    E(p) = relativistic ? p^2/(hypot(1,p)+1) : p^2/2
    v(p) = relativistic ? p/hypot(1,p) : p
    weights = @. exp(-(σ*(ps-p0))^2)
    weights ./= sqrt(sum(abs2, weights))
    speed = sum(abs2(w)*v(p) for (w,p) in zip(weights,ps))
    amplitudes = weights .* cis.(-t .* E.(ps))
    ψ = [sqrt(dp/(2π))*sum(a*cis(p*x) for (a,p) in zip(amplitudes,ps)) for x in xs]
    (; ψ, ρ=abs2.(ψ), speed, centre=t*speed, period=2π/dp)
end

"""Exact Schrödinger density for comparison with the Fourier sum."""
function gaussian_density(x,t; p0=1.5, σ=2.0)
    σ > 0 || throw(ArgumentError("Require σ > 0"))
    width = hypot(σ,t/(2σ))
    exp(-0.5*((x-p0*t)/width)^2)/(sqrt(2π)*width)
end
end
