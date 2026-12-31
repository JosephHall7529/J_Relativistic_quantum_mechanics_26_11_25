module ExchangeLab
export exchange_project, pair_state, pair_density, marginal_density, conditional_density, spin_state, spin_pair_state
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
# Original visualisation marginalisation: rows are x₂, columns x₁.
function marginal_density(rho; dx)
    dx>0 || throw(ArgumentError("positive grid spacing required"))
    vec(sum(rho; dims=1))*dx
end
function conditional_density(xs,x0,a,b,L;kind=:boson)
    phi(n)=0<=x0<=L ? sqrt(2/L)*sinpi(n*x0/L) : 0.
    m=kind==:distinguishable ? abs2(phi(a)) : (abs2(phi(a))+abs2(phi(b)))/2
    d=[abs2(pair_state(x0,y,a,b,L;kind)) for y in xs]
    m>eps(Float64)/L || return nothing
    d/m
end
# Basis: ↑↑, ↑↓, ↓↑, ↓↓; units ℏ=1.
function spin_state(S::Integer,M::Integer)
    S in (0,1) && abs(M)<=S || throw(ArgumentError("invalid spin quantum numbers"))
    S==0 && return [0.,1.,-1.,0.]/sqrt(2)
    M==1 && return [1.,0.,0.,0.]
    M==-1 && return [0.,0.,0.,1.]
    [0.,1.,1.,0.]/sqrt(2)
end
spin_pair_state(x,y,a,b,L;S=0,M=0)=pair_state(x,y,a,b,L;kind=S==0 ? :boson : :fermion)*spin_state(S,M)
end
