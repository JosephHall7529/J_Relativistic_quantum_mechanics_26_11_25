module SpatialPauli

using FFTW, LinearAlgebra
export Grid, Problem, solve, observables, state_error, energy, dense_reference, initial_state

"""Periodic square transverse grid; coordinates measured in initial RMS widths σ."""
struct Grid
    n::Int
    L::Float64
    dx::Float64
    x::Vector{Float64}
    k2::Matrix{Float64}
    function Grid(n::Integer=64, L::Real=16.)
        n ≥ 4 && iseven(n) || throw(ArgumentError("n must be even and ≥ 4"))
        isfinite(L) && L > 0 || throw(ArgumentError("L must be positive and finite"))
        dx = Float64(L/n)
        x = collect(-n÷2:n÷2-1) .* dx
        k = 2π/L .* vcat(0:n÷2-1, -n÷2:-1)
        new(n, L, dx, x, [a^2+b^2 for a in k, b in k])
    end
end

"""H = -∇²/2 - (bx σx + bz σz); bx=-g*x, bz=bias+g*z.
Fields are dimensionless, magnet is static for t, then zero for drift.
"""
Base.@kwdef struct Problem
    g::Float64 = 1.
    bias::Float64 = 1.
    t::Float64 = .5
    drift::Float64 = .5
    p::Float64 = .5
    transverse::Bool = true
end
function validate(p::Problem)
    all(isfinite, (p.g,p.bias,p.t,p.drift,p.p)) || throw(ArgumentError("nonfinite parameter"))
    p.t ≥ 0 && p.drift ≥ 0 && 0 ≤ p.p ≤ 1 || throw(ArgumentError("invalid time or population"))
end

struct Spinor
    up::Matrix{ComplexF64}  # first index x, second z; cell amplitudes include dx
    down::Matrix{ComplexF64}
end
function initial_state(grid::Grid, p::Problem)
    validate(p)
    a = ComplexF64[exp(-(x^2+z^2)/4) for x in grid.x, z in grid.x]
    a ./= norm(a)
    Spinor(sqrt(p.p).*a, sqrt(1-p.p).*a)
end

# Cached FFT plans and phase operators; no per-step FFT planning or exp calls.
function kinetic_operator(grid, dt, plan, inverse)
    multiplier = cis.(-dt/2 .* grid.k2)
    function apply!(s)
        for a in (s.up,s.down)
            plan * a
            a .*= multiplier
            inverse * a
        end
        s
    end
end
function magnetic_operator(grid, p, dt)
    bx = [p.transverse ? -p.g*x : 0. for x in grid.x, z in grid.x]
    bz = [p.bias+p.g*z for x in grid.x, z in grid.x]
    r = hypot.(bx,bz)
    c = cos.(dt .* r)
    f = dt .* sinc.(dt .* r ./ π) # sin(dt*r)/r including r=0
    d = complex.(c, f .* bz)
    o = im .* f .* bx
    function apply!(s)
        @inbounds for k in eachindex(s.up)
            a,b = s.up[k],s.down[k]
            s.up[k] = d[k]*a + o[k]*b
            s.down[k] = o[k]*a + conj(d[k])*b
        end
        s
    end
end

"""Propagate with Lie (order 1), Strang (order 2) or Yoshida triple Strang (order 4).
The magnet/free-flight switch is a step boundary; negative fourth-order substeps
are valid for this time-independent, reversible magnetic Hamiltonian only.
"""
function solve(grid::Grid=Grid(), p::Problem=Problem(); steps::Integer=100, method::Symbol=:strang)
    steps > 0 || throw(ArgumentError("steps must be positive"))
    method ∈ (:lie,:strang,:yoshida) || throw(ArgumentError("unknown splitting method"))
    s = initial_state(grid,p)
    plan=plan_fft!(s.up; flags=FFTW.ESTIMATE)
    inverse=plan_ifft!(s.up; flags=FFTW.ESTIMATE)
    dt=p.t/steps
    function build_strang(h)
        half_kinetic=kinetic_operator(grid,h/2,plan,inverse)
        full_magnetic=magnetic_operator(grid,p,h)
        s -> (half_kinetic(s); full_magnetic(s); half_kinetic(s); s)
    end
    if p.t > 0
        advance = if method == :lie
            k=kinetic_operator(grid,dt,plan,inverse); m=magnetic_operator(grid,p,dt)
            s -> (k(s); m(s); s)
        elseif method == :strang
            build_strang(dt)
        else
            w=1/(2-cbrt(2.)); v=1-2w
            a=build_strang(w*dt); b=build_strang(v*dt)
            s -> (a(s); b(s); a(s); s)
        end
        for _ in 1:steps
            advance(s)
        end
    end
    magnet_energy=energy(grid,p,s)
    p.drift > 0 && kinetic_operator(grid,p.drift,plan,inverse)(s)
    (;state=s, magnet_energy)
end

"""Energy in the magnetic Hamiltonian (evaluate before switching off the field)."""
function energy(grid::Grid,p::Problem,s::Spinor)
    a,b=s.up,s.down
    kinetic=sum(grid.k2 .* (abs2.(fft(a)) .+ abs2.(fft(b))))/(2grid.n^2)
    potential=0.
    for j in eachindex(grid.x), i in eachindex(grid.x)
        bx=p.transverse ? -p.g*grid.x[i] : 0.
        bz=p.bias+p.g*grid.x[j]
        potential -= bz*(abs2(a[i,j])-abs2(b[i,j])) + 2bx*real(conj(a[i,j])*b[i,j])
    end
    kinetic+potential
end

function observables(grid::Grid,s::Spinor; edge_width::Real=1.)
    u,d=abs2.(s.up),abs2.(s.down)
    P,Q=sum(u),sum(d); nrm=P+Q
    R=dot(vec(s.down),vec(s.up))
    up=vec(sum(u;dims=1)); down=vec(sum(d;dims=1))
    edge=sum(u[i,j]+d[i,j] for j in eachindex(grid.x), i in eachindex(grid.x)
        if abs(grid.x[i]) ≥ grid.L/2-edge_width || abs(grid.x[j]) ≥ grid.L/2-edge_width)
    (;norm=nrm,P,Q,R,purity=(P^2+Q^2+2abs2(R))/nrm^2,edge=edge/nrm,
     zu=P>0 ? dot(grid.x,up)/P : NaN,zd=Q>0 ? dot(grid.x,down)/Q : NaN,up,down)
end

"""Phase-aligned relative L² error of cell amplitudes on the *same* grid."""
function state_error(a::Spinor,b::Spinor)
    c=dot(vec(b.up),vec(a.up))+dot(vec(b.down),vec(a.down))
    phase=iszero(c) ? 1. : c/abs(c)
    hypot(norm(a.up-phase*b.up),norm(a.down-phase*b.down))/hypot(norm(b.up),norm(b.down))
end

"""Independent dense matrix exponential on a small spectral grid. O(n⁶) work,
O(n⁴) storage; not intended for production grids."""
function dense_reference(grid::Grid,p::Problem)
    grid.n ≤ 12 || throw(ArgumentError("dense reference limited to n≤12"))
    validate(p)
    n=grid.n; N=n^2
    T=zeros(ComplexF64,N,N)
    for j in 1:N
        a=zeros(ComplexF64,n,n); a[j]=1
        T[:,j]=vec(ifft(grid.k2 .* fft(a))/2)
    end
    bx=vec([p.transverse ? -p.g*x : 0. for x in grid.x,z in grid.x]); bz=vec([p.bias+p.g*z for x in grid.x,z in grid.x])
    H=Hermitian([T-Diagonal(bz) -Diagonal(bx); -Diagonal(bx) T+Diagonal(bz)])
    a=initial_state(grid,p); v=vcat(vec(a.up),vec(a.down))
    v=exp(-im*p.t*Matrix(H))*v
    s=Spinor(reshape(v[1:N],n,n),reshape(v[N+1:end],n,n))
    for a in (s.up,s.down)
        a .= ifft(cis.(-p.drift/2 .* grid.k2).*fft(a))
    end
    s
end
end
