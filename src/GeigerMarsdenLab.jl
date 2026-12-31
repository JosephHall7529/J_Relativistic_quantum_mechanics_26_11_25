module GeigerMarsdenLab
using Random, Statistics
using ..ScatteringLab: coulomb_angle
export detector_events, angular_fit, expected_bins
function detector_events(N;seed=42,bmax=2.,E=1.,alpha=1.,edges=collect(0.:10.:180.))
    rng=MersenneTwister(seed);counts=zeros(Int,length(edges)-1)
    for _ in 1:N
        theta=rad2deg(coulomb_angle(bmax*sqrt(rand(rng)),E,alpha))
        j=searchsortedlast(edges,theta)
        j==length(edges) && (j-=1)
        1<=j<length(edges) && (counts[j]+=1)
    end
    counts
end
function expected_bins(N; bmax=2.,E=1.,alpha=1.,edges=collect(0.:10.:180.))
    b(t)=t==0 ? bmax : min(bmax,alpha/(2E*tand(t/2)))
    [N*(b(edges[i])^2-b(edges[i+1])^2)/bmax^2 for i in 1:length(edges)-1]
end
function angular_fit(theta,counts)
    x=log.(sind.(theta./2));y=log.(counts)
    n=-sum((x.-mean(x)).*(y.-mean(y)))/sum(abs2,x.-mean(x))
    (;n,A=exp(mean(y.+4x)))
end
end
