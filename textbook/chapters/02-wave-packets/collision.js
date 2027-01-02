// Incoming scattering states, delta-normalised in positive momentum.
const stationary = typeof module === 'undefined' ? scatter : require('../../assets/js/barrier.js')
function collision(p,s,V,a) {
  const dk=.025, dx=.125, N=1536, x=j=>(j-N/2+.5)*dx
  const modes=[]
  let norm=0,transmission=0,below=0
  for(let m=1;m<=160;m++){
    const k=m*dk,E=k*k/2,w=Math.exp(-((s*(k-p))**2))
    if(w<1e-10) continue
    const {wave,T}=stationary(E,V,a)
    norm+=w*w
    transmission+=w*w*T
    if(E<V) below+=w*w*T
    const u=new Float64Array(N),v=new Float64Array(N)
    for(let j=0;j<N;j++){
      const [r,i]=wave(x(j))
      u[j]=r*w; v[j]=i*w
    }
    modes.push({u,v,k,E})
  }
  function frame(t,stride=1){
    const re=new Float64Array(N),im=new Float64Array(N)
    for(const {u,v,k,E} of modes){
      const phase=20*k-E*t,c=Math.cos(phase),b=Math.sin(phase)
      for(let j=0;j<N;j+=stride){
        re[j]+=u[j]*c-v[j]*b
        im[j]+=u[j]*b+v[j]*c
      }
    }
    const mass=[0,0,0],rho=new Float64Array(N)
    for(let j=0;j<N;j+=stride){
      rho[j]=(re[j]**2+im[j]**2)*dk/(2*Math.PI*norm)
      mass[x(j)<0?0:x(j)<a?1:2]+=rho[j]*dx*stride
    }
    return {rho,mass}
  }
  return {frame,x,transmission:transmission/norm,below:below/norm,end:42/p}
}
if(typeof module!=='undefined') module.exports=collision
