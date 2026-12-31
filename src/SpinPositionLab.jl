module SpinPositionLab
export state
function state(G,t,T,s,p)
    h=1.054571817e-34; m=107.8682*1.66053906660e-27; F=9.2740100783e-24*G
    k=F*t; d=F*t^2/(2m); z=d+k*T/m
    w=s*hypot(1,h*(t+T)/(2m*s^2))
    C=exp(-d^2/(2s^2)-2s^2*k^2/h^2)
    off=sqrt(p*(1-p))*C
    rho=[p off;off 1-p]
    l=clamp((1-hypot(2p-1,2off))/2,0.,.5)
    S=l==0 ? 0. : -l*log2(l)-(1-l)*log2(1-l)
    (;z,w,k,C,rho,purity=1-2p*(1-p)*(1-C^2),S,plusX=.5+off)
end
end
