module DiffractionLab
export electron_wavelength, grating_intensity, diffraction_angle
electron_wavelength(V)=1.22642597/sqrt(V)
function grating_intensity(theta,V,d,N)
    x=pi*d*sind(theta)/electron_wavelength(V)
    abs(sin(x))<1e-10 ? 1. : (sin(N*x)/(N*sin(x)))^2
end
function diffraction_angle(V,d,n=1)
    s=n*electron_wavelength(V)/d
    abs(s)<=1 ? asind(s) : nothing
end
end
