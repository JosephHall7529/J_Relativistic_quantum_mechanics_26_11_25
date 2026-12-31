module InverseLab
using ..TensorLab: coupled_deuteron
export halton, dominates, pareto_front, scan_potentials, evaluate_potential, write_scan
# Point-nucleon radius is a provisional model-dependent comparison, not charge radius.
const TARGETS=(2.224566,0.2859,0.857438,1.975)
const BOUNDS=((35.,110.),(-65.,0.),(1.,2.4),(0.8,3.))
function halton(i::Integer,b::Integer)
    i>=0 && b>=2 || throw(ArgumentError("invalid index/base"))
    f=1.;s=0.
    while i>0
        f/=b;s+=f*(i%b);i=div(i,b)
    end
    s
end
dominates(a,b)=all(a .<= b) && any(a .< b)
pareto_front(rows)=[a for a in rows if !any(b->dominates(b.f,a.f),rows)]
function evaluate_potential(t;N=100,rmax=25.,targets=TARGETS)
    s=coupled_deuteron(Vc=t[1],Vt=t[2],R=t[3],Rt=t[4];N,rmax)
    s.bound || return nothing
    o=s.observables;y=(-s.E,o.quadrupole,o.magnetic,o.rms)
    f=abs.(y./targets .- 1)
    (;t,y,f,pd=o.PD)
end
function scan_potentials(;samples=128,N=100,rmax=25.,fineN=240,fineR=30.,bounds=BOUNDS,targets=TARGETS)
    rows=NamedTuple[]
    for i in 1:samples
        t=ntuple(k->bounds[k][1]+(bounds[k][2]-bounds[k][1])*halton(i,(2,3,5,7)[k]),4)
        a=evaluate_potential(t;N,rmax,targets)
        isnothing(a) || push!(rows,a)
    end
    coarse=pareto_front(rows)
    fine=NamedTuple[]
    for a in coarse
        b=evaluate_potential(a.t;N=fineN,rmax=fineR,targets)
        isnothing(b) || push!(fine,b)
    end
    (;attempted=samples,rows,coarse,fine,pareto=pareto_front(fine))
end
function write_scan(path,rows)
    open(path,"w") do io
        println(io,"Vc,Vt,R,Rt,B,Q,mu,rm,errB,errQ,errMu,errRm,PD")
        for a in rows
            println(io,join((a.t...,a.y...,a.f...,a.pd),","))
        end
    end
end
end
