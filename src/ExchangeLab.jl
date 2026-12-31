module ExchangeLab
export exchange_project, pair_state, pair_density
using LinearAlgebra
# Recovered from the original two-particle eigenstate projection.
# Exchange is transpose, NOT adjoint; reject a vanishing projection.
function exchange_project(A, sign; dx=1)
    sign in (-1,1) || throw(ArgumentError("sign must be ±1"))
    size(A,1)==size(A,2) && dx>0 || throw(ArgumentError("square grid and positive dx required"))
    B = (A + sign*transpose(A))/2
    n = norm(B)*dx
    n > eps(Float64)*norm(A)*dx || throw(ArgumentError("Forbidden or zero state"))
    B/n
end
function pair_state(x, y, a::Integer, b::Integer, L; kind=:boson)
    a>=1 && b>=1 && L>0 || throw(ArgumentError("positive modes and width required"))
    kind in (:distinguishable,:boson,:fermion) || throw(ArgumentError("unknown kind"))
    kind==:fermion && a==b && throw(ArgumentError("Pauli exclusion"))
    phi(n,z)=0<=z<=L ? sqrt(2/L)*sinpi(n*z/L) : 0.
    A=phi(a,x)*phi(b,y)
    kind==:distinguishable && return A
    B=phi(b,x)*phi(a,y)
    (A+(kind==:boson ? B : -B))/sqrt(2*(1+(a==b)))
end
pair_density(xs,a,b,L;kind=:boson)=[abs2(pair_state(x,y,a,b,L;kind)) for y in xs,x in xs]
end
