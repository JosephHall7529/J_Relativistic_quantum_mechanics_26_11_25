module TensorLab
using LinearAlgebra, DelimitedFiles
using ..NuclearLab: radial_observables
export coupled_deuteron, read_av18
# Smooth phenomenological potentials, not Argonne v18.
function coupled_deuteron(;Vc=65.,Vt=-20.,R=1.5,Rt=1.5,rmax=25.,N=400)
    R>0 && Rt>0 && rmax>0 && N>=10 || throw(ArgumentError("invalid grid"))
    h=rmax/(N+1); r=collect(1:N).*h; C=197.3269804^2/(2*469.459)
    vc=-Vc.*exp.(-(r./R).^2)
    vt=Vt.*(r./Rt).^2 .* exp.(-(r./Rt).^2)
    # Interleaved S,D coordinates; Dirichlet boundaries at 0 and rmax.
    H=zeros(2N,2N)
    for i in 1:N
        a=2i-1;b=2i
        H[a,a]=2C/h^2+vc[i]; H[b,b]=H[a,a]+6C/r[i]^2-2vt[i]
        H[a,b]=H[b,a]=sqrt(8)*vt[i]
        if i<N
            H[a,a+2]=H[a+2,a]=H[b,b+2]=H[b+2,b]=-C/h^2
        end
    end
    e=eigen(Symmetric(H),1:1); E=e.values[1]
    y=e.vectors[:,1]/sqrt(h); y .*= sign(y[2argmax(abs.(y[1:2:end]))-1])
    rr=[0.;r;rmax]; u=[0.;y[1:2:end];0.]; w=[0.;y[2:2:end];0.]
    (;r=rr,u,w,E,bound=E<0,observables=E<0 ? radial_observables(rr,u,w) : nothing)
end
# Original notebook columns: r,u,du/dr,w,dw/dr; headerless numeric CSV.
function read_av18(path; delim=',')
    a=readdlm(path,delim,Float64;comments=true)
    size(a,2)>=5 || throw(ArgumentError("expected r,u,du/dr,w,dw/dr"))
    r=a[:,1];u=a[:,2];w=a[:,4]
    (;r,u,w,observables=radial_observables(r,u,w))
end
end
