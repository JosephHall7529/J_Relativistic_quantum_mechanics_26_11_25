include(joinpath(@__DIR__, "src", "BoxLab.jl"))
using .BoxLab

L, n, w, phase = 6.0, 2, 0.5, 0.0
gap = energy(n,L) - energy(1,L)
t = π/gap
xs = range(0, L; length=1001)
schrodinger = density(xs, n,L,w,phase,t)
relativistic = density(xs, n,L,w,phase,t; relativistic=true)
for (name, ρ) in (("Schrödinger", schrodinger), ("Relativistic", relativistic))
    println(name, "   norm = ", sum(ρ)*step(xs), "   ⟨x⟩ = ", sum(xs .* ρ)*step(xs))
end

# Experiment 02. Change these three values and re-evaluate this section.
include(joinpath(@__DIR__, "src", "PacketLab.jl"))
using .PacketLab
packet_x = range(-48,48; length=1201)
packet_t, momentum, spread = 8.0, 1.5, 2.0
free = packet(packet_x,packet_t; p0=momentum, σ=spread)
positive = packet(packet_x,packet_t; p0=momentum, σ=spread, relativistic=true)
for result in (free, positive)
    println("⟨v⟩ = ", result.speed, "   ⟨x⟩ = ", result.centre)
end
