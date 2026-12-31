module SternGerlachLab
export beam, sequence
function beam(G,v,L,D,sigma;mass=107.8682,moment=1.)
    m=mass*1.66053906660e-27; μ=moment*9.2740100783e-24
    τ=L/v; T=D/v; a=μ*G/m
    (;a,t=τ,T,z=a*τ*(τ/2+T),width=sigma*hypot(1,1.054571817e-34*(τ+T)/(2m*sigma^2)),kick=m*a*τ)
end
function sequence(β,γ)
    p=cos(β/2)^2; q=cos((γ-β)/2)^2
    (;p,q,selected=p*q,unselected=p*q+(1-p)*(1-q),direct=cos(γ/2)^2)
end
end
