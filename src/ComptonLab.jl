module ComptonLab
export scatter
function scatter(E,θ)
    m=510.99895; f=E/(1+E/m*(1-cos(θ))); px=E-f*cos(θ); py=-f*sin(θ)
    (;f,px,py,T=E-f,shift=1.239841984*(1/f-1/E),kn=.5*(f/E)^2*(f/E+E/f-sin(θ)^2))
end
end
