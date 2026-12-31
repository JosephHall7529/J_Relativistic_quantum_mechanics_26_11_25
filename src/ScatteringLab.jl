module ScatteringLab
export coulomb_angle, rutherford, coulomb_trajectory, squarewell_phase, swave_cross_section, scattering_length
# Repulsive Coulomb potential alpha/r, mass mu=1.
coulomb_angle(b,E,alpha)=2atan(alpha,2E*b)
rutherford(theta,E,alpha)=(alpha/(4E))^2/sin(theta/2)^4
function coulomb_trajectory(b,E,alpha;dt=.008)
    x=[-35.,float(b)]; v=[sqrt(2*(E-alpha/sqrt(sum(abs2,x)))),0.]
    pts=[copy(x)]; acc(x)=alpha*x/sqrt(sum(abs2,x))^3
    for i in 1:50000
        v+=dt/2*acc(x);x+=dt*v;v+=dt/2*acc(x)
        i%12==0 && push!(pts,copy(x))
        sqrt(sum(abs2,x))>36 && sum(x.*v)>0 && break
    end
    (;pts,energy=sum(abs2,v)/2+alpha/sqrt(sum(abs2,x)))
end
# Recovered square-well log-derivative matching and S-wave cross section
# from NuclearPhysics.ipynb cells 116–121. Phase defined modulo pi.
function squarewell_phase(k,V,R;C=41.471)
    q=sqrt(k^2+V/C)
    atan(k*sin(q*R),q*cos(q*R))-k*R
end
swave_cross_section(k,V,R;C=41.471)=4pi*sin(squarewell_phase(k,V,R;C))^2/k^2
function scattering_length(V,R;C=41.471)
    V==0 && return 0.
    q=sqrt(V/C)
    R-tan(q*R)/q
end
end
