module PhysicsInformedLab
using ..TensorLab: coupled_deuteron
export sensitivities, constrained_depth, benchmark_constraint
function sensitivities(s,t)
    Vc,Vt,R,Rt=t
    r=s.r; u=s.u; w=s.w; h=r[2]-r[1]
    d=u.^2+w.^2; z=(r./Rt).^2; c=exp.(-(r./R).^2)
    q=z.*exp.(-z); mix=2sqrt(8).*u.*w-2w.^2
    h.*(-sum(c.*d),sum(q.*mix),-sum(Vc.*c.*2 .*r.^2 ./R^3 .*d),sum(Vt.*q.*2 .*(z.-1)./Rt.*mix))
end
function constrained_depth(t;method=:newton,guess=72.5,bounds=(35.,110.),binding=2.224566,tol=1e-5,N=100,rmax=30.)
    lo,hi=bounds; calls=0
    function ev(v)
        calls+=1
        coupled_deuteron(Vc=v,Vt=t[1],R=t[2],Rt=t[3];N,rmax)
    end
    a=ev(lo);b=ev(hi)
    if a.E+binding<0 || b.E+binding>0
        return (;calls,solution=nothing)
    end
    v=clamp(guess,lo,hi)
    for _ in 1:60
        s=ev(v);f=s.E+binding;theta=(v,t...);G=sensitivities(s,theta)
        abs(f)<tol && return (;calls,solution=(;theta,G,s))
        if f>0
            lo=v
        else
            hi=v
        end
        next=v-f/G[1]
        v=method==:bisect || !(lo<next<hi) ? (lo+hi)/2 : next
    end
    (;calls,solution=nothing)
end
function benchmark_constraint(;N=100,rmax=30.)
    points=[(g,R,Rt) for R in (1.2,1.5,1.8) for Rt in (1.2,1.8,2.4) for g in (-10.,-20.,-30.,-40.)]
    out=Dict()
    for method in (:bisect,:newton,:predict)
        calls=0; rows=NamedTuple[];prev=nothing
        elapsed=@elapsed for t in points
            guess=72.5
            if method==:predict && !isnothing(prev)
                guess=prev.theta[1]-sum(prev.G[i+1]*(t[i]-prev.theta[i+1]) for i in 1:3)/prev.G[1]
            end
            a=constrained_depth(t;method=method==:bisect ? :bisect : :newton,guess,N,rmax)
            calls+=a.calls
            if !isnothing(a.solution)
                prev=a.solution;push!(rows,prev)
            end
        end
        out[method]=(;calls,rows,elapsed)
    end
    out
end
end
