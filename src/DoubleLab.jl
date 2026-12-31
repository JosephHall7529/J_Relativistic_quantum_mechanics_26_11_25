module DoubleLab
using LinearAlgebra
using ..BarrierLab: scatter_state
export pair_transmission, double_run, potential_run, replay_csv

function pair_transmission(k,V,a,gap)
    k > 0 && gap >= 0 || throw(ArgumentError("Require k > 0 and gap ≥ 0"))
    beam = scatter_state(k^2/2,V,a)
    beam.T^2 / abs2(1-beam.r^2*cis(2*k*gap))
end

"""Evolve two identical barriers. Lengths should be multiples of dx."""
function double_run(; p=1.483, σ=4., V=2., a=1., gap=1., dx=1/16, dt=0.025, steps=1440, stride=6)
    a > 0 && gap > 0 && V >= 0 || throw(ArgumentError("Invalid barriers"))
    wall(z) = (0 <= z < a || a+gap <= z < 2*a+gap) ? V : 0.
    potential_run(wall; p, σ, dx, dt, steps, stride, region=(a,a+gap), edge=2*a+gap)
end

"""Evolve a real static potential. well measures probability in region."""
function potential_run(V; p=1.5, σ=3., dx=1/16, dt=0.025, steps=1440,
                       stride=6, region=(-8.,12.), edge=region[2])
    σ > 0 && dx > 0 && dt > 0 && steps >= 0 && stride > 0 ||
        throw(ArgumentError("Invalid packet or grid"))
    x = (-96+dx/2):dx:96
    n = length(x)
    potential = Float64.(V.(x))
    all(isfinite,potential) || throw(ArgumentError("Non-finite potential"))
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
    well = probability((x .>= region[1]) .& (x .< region[2]))
    right = probability(x .>= edge)
    (; x,t,ρ,well,right,potential)
end

"""Replay a CSV saved by the potential editor, using its original grid."""
function replay_csv(path)
    lines = readlines(path)
    length(lines)==321 && lines[1]=="x,V,p,sigma" || throw(ArgumentError("Expected editor CSV"))
    rows = [parse.(Float64,split(line,',')) for line in lines[2:end]]
    p, σ = rows[1][3:4]
    for (j,row) in enumerate(rows)
        length(row)==4 && all(isfinite,row) && row[1]==-8+(j-0.5)/16 &&
            row[3]==p && row[4]==σ || throw(ArgumentError("Invalid row $j"))
    end
    V(x) = -8 <= x < 12 ? rows[1+floor(Int,(x+8)*16)][2] : 0.
    potential_run(V; p, σ)
end
end
