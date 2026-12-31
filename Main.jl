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
