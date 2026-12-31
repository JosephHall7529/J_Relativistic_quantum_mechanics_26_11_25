module BarrierLab
export scatter_state

"""Stationary Schrödinger scattering for V on [0,a], unit incident amplitude."""
function scatter_state(E, V, a)
    E > 0 && V >= 0 && a >= 0 || throw(ArgumentError("Require E > 0, V ≥ 0 and a ≥ 0"))
    k = sqrt(2*E)
    q = sqrt(complex(2*(E-V)))
    S(d) = iszero(q) ? d : sin(q*d)/q
    inside(d) = cos(q*d) + im*k*S(d)
    # Start with unit outgoing amplitude at a. Match ψ and ψ′ at zero.
    value = inside(-a)
    slope = -q^2*S(-a) + im*k*cos(q*a)
    incident = (value + slope/(im*k))/2
    reflected = (value - slope/(im*k))/2
    r, t = reflected/incident, inv(incident)
    function ψ(x)
        x < 0 && return cis(k*x) + r*cis(-k*x)
        x > a && return t*cis(k*(x-a))
        t*inside(x-a)
    end
    (; R=abs2(r), T=abs2(t), r, t, ψ)
end
end
