module CollisionLab
using ..BarrierLab: scatter_state
export collision_frame

"""Superpose positive-momentum scattering states. Use a uniform grid of cell centres."""
function collision_frame(xs, t; p=1.5, σ=3., V=1.1, a=1.25, dk=0.025)
    p > 0 && σ > 0 && dk > 0 && step(xs) > 0 || throw(ArgumentError("Positive momentum, spread and grid steps required"))
    ψ = zeros(ComplexF64, length(xs))
    norm = transmitted = below = 0.0
    for m in 1:ceil(Int, (p+5/σ)/dk)
        k = m*dk
        E = k^2/2
        w = exp(-(σ*(k-p))^2)
        w < 1e-10 && continue
        beam = scatter_state(E,V,a)
        norm += w^2
        transmitted += w^2*beam.T
        if E < V
            below += w^2*beam.T
        end
        phase = w*cis(20*k-E*t)
        ψ .+= phase .* beam.ψ.(xs)
    end
    norm > 0 || throw(ArgumentError("Reduce dk to resolve the packet"))
    ψ .*= sqrt(dk/(2π*norm))
    ρ = abs2.(ψ)
    mass = zeros(3)
    for (x,y) in zip(xs,ρ)
        region = x < 0 ? 1 : x < a ? 2 : 3
        mass[region] += y*step(xs)
    end
    (; ψ, ρ, mass, transmission=transmitted/norm, below=below/norm)
end
end
