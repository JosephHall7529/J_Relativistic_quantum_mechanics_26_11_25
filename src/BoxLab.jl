module BoxLab
export energy, state, density

# Natural units. Rationalised kinetic energy avoids cancellation at small p.
function energy(n, L; relativistic=false)
    n >= 1 && L > 0 || throw(ArgumentError("Require n ≥ 1 and L > 0"))
    p = n * π / L
    relativistic ? p^2 / (hypot(1, p) + 1) : p^2 / 2
end

"""Return a callable wavefunction for modes 1 and n at time t."""
function state(n::Integer, L, w, phase, t; relativistic=false)
    n >= 2 && 0 <= w <= 1 || throw(ArgumentError("Require n ≥ 2 and 0 ≤ w ≤ 1"))
    a = sqrt(1-w) * cis(-energy(1, L; relativistic)*t)
    b = sqrt(w) * cis(phase-energy(n, L; relativistic)*t)
    x -> 0 <= x <= L ? sqrt(2/L)*(a*sinpi(x/L)+b*sinpi(n*x/L)) : 0im
end

function density(xs, args...; kwargs...)
    ψ = state(args...; kwargs...)
    abs2.(ψ.(xs))
end
end
