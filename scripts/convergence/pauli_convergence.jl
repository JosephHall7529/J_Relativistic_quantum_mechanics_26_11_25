# Included by the generator; can also run independently.
if !isdefined(Main,:SpatialPauli)
    include(joinpath(@__DIR__,"..","..","src","Solvers","SpatialPauli.jl"))
end
using .SpatialPauli, Statistics, FFTW, LinearAlgebra

function convergence_study()
    p=Problem(); grid=Grid(64,16)
    ref=solve(grid,p;steps=1024,method=:yoshida).state
    e0=energy(grid,p,initial_state(grid,p))
    time=NamedTuple[]
    for method in (:lie,:strang,:yoshida)
        prev=NaN
        for steps in (4,8,16,32,64,128)
            sol=solve(grid,p;steps,method) # warm-up (includes FFT planning)
            error=state_error(sol.state,ref)
            duration=median([@elapsed solve(grid,p;steps,method) for _ in 1:3])
            a=observables(grid,sol.state)
            push!(time,(;method=string(method),steps,dt=p.t/steps,error,order=log2(prev/error),
                        norm_error=abs(a.norm-1),energy_error=abs(sol.magnet_energy-e0),milliseconds=1000duration))
            prev=error
        end
    end
    finegrid=Grid(128,16); fine=solve(finegrid,p;steps=256,method=:yoshida).state
    fineobs=observables(finegrid,fine)
    space=NamedTuple[]
    for n in (16,32,64)
        gg=Grid(n,16); ss=solve(gg,p;steps=256,method=:yoshida).state
        stride=finegrid.n÷n
        # All grids share coordinate origin and endpoint convention; restrict and
        # renormalise reference cell amplitudes to the coarse sampling grid.
        u=copy(fine.up[1:stride:end,1:stride:end]); d=copy(fine.down[1:stride:end,1:stride:end]); a=hypot(norm(u),norm(d))
        target=SpatialPauli.Spinor(u./a,d./a)
        obs=observables(gg,ss)
        push!(space,(;n,dx=gg.dx,error=state_error(ss,target),purity_error=abs(obs.purity-fineobs.purity),edge=obs.edge))
    end
    big=Grid(96,24); b=observables(big,solve(big,p;steps=256,method=:yoshida).state)
    domain=NamedTuple[]
    for L in (8.,12.,16.,24.)
        gg=Grid(round(Int,L/.25),L); a=observables(gg,solve(gg,p;steps=256,method=:yoshida).state)
        push!(domain,(;L,n=gg.n,dx=gg.dx,edge=a.edge,purity_error=abs(a.purity-b.purity),centroid_error=max(abs(a.zu-b.zu),abs(a.zd-b.zd))))
    end
    small=Grid(8,8); exact=dense_reference(small,p)
    dense=[(;method=string(method),steps=64,error=state_error(solve(small,p;steps=64,method).state,exact)) for method in (:lie,:strang,:yoshida)]
    (;time,space,domain,dense,threads=FFTW.get_num_threads(),cpu=Sys.CPU_NAME)
end
abspath(PROGRAM_FILE)==(@__FILE__) && display(convergence_study())
