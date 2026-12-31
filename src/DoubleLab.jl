module DoubleLab
using LinearAlgebra
using ..BarrierLab: scatter_state
export pair_transmission, double_run

function pair_transmission(k,V,a,gap)
    k > 0 && gap >= 0 || throw(ArgumentError("Require k > 0 and gap ≥ 0"))
    beam = scatter_state(k^2/2,V,a)
    beam.T^2 / abs2(1-beam.r^2*cis(2*k*gap))
end

"""Evolve two identical barriers. Lengths should be multiples of dx."""
function double_run(; p=1.483, σ=4., V=2., a=1., gap=1., dx=1/16, dt=0.025, steps=1440, stride=6)
    σ > 0 && a > 0 && gap > 0 && V >= 0 && dx > 0 && dt > 0 && steps >= 0 && stride > 0 ||
        throw(ArgumentError("Invalid packet, barrier or time grid"))
    x = (-96+dx/2):dx:96
    n = length(x)
    edge = 2*a+gap
    potential = [0 <= z < a || a+gap <= z < edge ? V : 0. for z in x]
    ψ = [exp(-(z+20)^2/(4*σ^2))*cis(p*z)/(2π*σ^2)^0.25 for z in x]
    off = fill(-im*dt/(4*dx^2),n-1)
    diagonal = @. 1 + im*dt/2*(1/dx^2 + potential)
    factor = lu(Tridiagonal(copy(off),diagonal,off))
    t = (0:stride:steps) .* dt
    ρ = zeros(n,length(t))
    y = similar(ψ)
    for j in 0:steps
        if j % stride == 0
            ρ[:,1+div(j,stride)] .= abs2.(ψ)
        end
        j == steps && break
        y .= 2 .* ψ
        ldiv!(factor,y)
        ψ .= y .- ψ
    end
    probability(mask) = vec(sum(ρ[mask,:]; dims=1))*dx
    well = probability((x .>= a) .& (x .< a+gap))
    right = probability(x .>= edge)
    (; x,t,ρ,well,right)
end
end
