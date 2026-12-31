module NuclearLab
using LinearAlgebra
export interacting_pair, slater_state, allowed_channel, shell_levels, deuteron_well, radial_observables
# Units ℏ=m=1. Project a symmetric Gaussian interaction into box orbitals.
function interacting_pair(;L=6.,g=0.,sigma=0.5,K=6,N=100,sign=1)
    L>0 && sigma>0 && K>=2 && N>=K && sign in (-1,1) || throw(ArgumentError("invalid parameters"))
    dx=L/N; x=((1:N).-0.5).*dx
    phi=[sqrt(2/L)*sinpi(a*z/L) for z in x,a in 1:K]
    pairs=[(a,b) for a in 1:K for b in a:K if sign==1 || a!=b]
    B=hcat([vec((phi[:,a]*transpose(phi[:,b])+sign*phi[:,b]*transpose(phi[:,a]))/sqrt(2*(1+(a==b)))) for (a,b) in pairs]...)
    V=vec([g*exp(-(u-v)^2/(2sigma^2)) for u in x,v in x])
    H=Diagonal([(a^2+b^2)*pi^2/(2L^2) for (a,b) in pairs])+dx^2*(B'*(V.*B))
    e=eigen(Symmetric(H)); psi=reshape(B*e.vectors[:,1],N,N)
    (;x,energy=e.values[1],psi,rho=abs2.(psi),separation=sum(abs2.(psi).*[abs(u-v) for u in x,v in x])*dx^2)
end
# Orthonormal spinless orbitals, one particle per mode.
function slater_state(xs,modes,L)
    length(xs)==length(modes) && L>0 && all(>(0),modes) || throw(ArgumentError("invalid orbitals"))
    length(unique(modes))==length(modes) || return 0.
    det([sqrt(2/L)*sinpi(n*x/L) for x in xs,n in modes])/sqrt(float(factorial(length(xs))))
end
allowed_channel(L,S,T)=L>=0 && S in (0,1) && T in (0,1) && isodd(L+S+T)
# S-wave finite spherical well, reduced mass in MeV/c², radius in fm.
function deuteron_well(;R=2.,V=36.,mu=469.459)
    R>0 && V>0 && mu>0 || throw(ArgumentError("positive parameters required"))
    C=197.3269804^2/(2mu); z=R*sqrt(V/C)
    z<=pi/2 && return nothing
    lo=pi/2; hi=min(z,pi-1e-12)
    for _ in 1:80
        q=(lo+hi)/2
        q*cot(q)+sqrt(max(0,z^2-q^2))>0 ? (lo=q) : (hi=q)
    end
    q=(lo+hi)/2; k=q/R; kap=sqrt(z^2-q^2)/R
    A=inv(sqrt(R/2-sin(2q)/(4k)+sin(q)^2/(2kap)))
    u(r)=r<0 ? 0. : r<=R ? A*sin(k*r) : A*sin(q)*exp(-kap*(r-R))
    (;binding=C*kap^2,u,kappa=kap)
end
# Recovered from NuclearPhysics.ipynb: reduced radial S/D amplitudes.
# Trapezoidal quadrature and consistent normalisation.
function radial_observables(r,u,w)
    length(r)==length(u)==length(w) && length(r)>=2 && all(>(0),diff(r)) || throw(ArgumentError("invalid radial grid"))
    integ(y)=sum(diff(r).*(y[1:end-1]+y[2:end])/2)
    s=integ(abs2.(u)); d=integ(abs2.(w)); n=s+d
    n>0 || throw(ArgumentError("zero state"))
    pd=d/n; mus=(5.58569468-3.8260854)/2
    (;norm=n,PS=s/n,PD=pd,rms=sqrt(integ(r.^2 .* (abs2.(u)+abs2.(w)))/n)/2,
      magnetic=mus-1.5*(mus-0.5)*pd,quadrupole=integ(r.^2 .* w .* (u-w/sqrt(8)))/(sqrt(50)*n))
end
# 3D oscillator + phenomenological spin-orbit term -lambda L·S.
function shell_levels(;Nmax=5,hw=1.,lambda=0.2)
    sort([(N=N,l=l,j=j,capacity=Int(2j+1),energy=hw*(N+1.5)-lambda*(j*(j+1)-l*(l+1)-0.75)/2)
      for N in 0:Nmax for l in N:-2:0 for j in (l==0 ? (0.5,) : (l-0.5,l+0.5))];by=x->x.energy)
end
end
