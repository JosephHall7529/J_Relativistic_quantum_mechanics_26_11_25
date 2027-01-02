const singleState = typeof module === 'undefined' ? scatter : require('./barrier.js')

// Sum round trips between identical barriers. Reflection phase is at the face.
function pairT(k,V,a,gap){
  const one=singleState(k*k/2,V,a)
  const [u,v]=one.wave(0)
  const b=(u-1)*Math.sin(k*gap)+v*Math.cos(k*gap)
  return one.T**2/(one.T**2+4*b*b)
}

// Crank–Nicolson on a cell-centred grid with zero exterior values.
// Store density in pairs of cells to share the packet viewer's 0.125 grid.
function doubleRun(p,s,V,a,gap){
  return evolve(p,s,z=>(z>=0 && z<a)||(z>=a+gap && z<2*a+gap)?V:0,
                0,2*a+gap,a,a+gap)
}

function evolve(p,s,potential,left,edge,wellStart=left,wellEnd=edge){
  const n=3072,dx=1/16,dt=.025,end=36
  const x=j=>(j+.5-n/2)*dx
  const vec=()=>new Float64Array(n)
  const u=vec(),v=vec(),ru=vec(),rv=vec(),fr=vec(),fi=vec()
  const b=dt/(4*dx*dx)
  // Factor the tridiagonal matrix once. Off-diagonals are -ib.
  for(let j=0;j<n;j++){
    const z=x(j),value=potential(z)
    const amp=Math.exp(-((z+20)**2)/(4*s*s))/(2*Math.PI*s*s)**.25
    u[j]=amp*Math.cos(p*z);v[j]=amp*Math.sin(p*z)
    const r=1+(j?b*b*ru[j-1]:0)
    const i=2*b+dt*value/2+(j?b*b*rv[j-1]:0)
    ru[j]=r/(r*r+i*i);rv[j]=-i/(r*r+i*i)
  }
  function advance(){
    // Solve (I+iHdt/2)y = 2ψ, then replace ψ with y-ψ.
    let re=0,im=0
    for(let j=0;j<n;j++){
      const r=2*u[j]-b*im,i=2*v[j]+b*re
      fr[j]=re=r*ru[j]-i*rv[j]
      fi[j]=im=i*ru[j]+r*rv[j]
    }
    re=im=0
    for(let j=n-1;j>=0;j--){
      const r=fr[j]-b*(im*ru[j]+re*rv[j])
      const i=fi[j]+b*(re*ru[j]-im*rv[j])
      u[j]=r-u[j];v[j]=i-v[j];re=r;im=i
    }
  }
  const frames=[]
  for(let step=0;step<=1440;step++){
    if(step)advance()
    if(step%6)continue
    const rho=new Float64Array(n/2),mass=[0,0,0]
    let well=0, kinetic=0, potentialEnergy=0
    const real=new Float64Array(n),imag=new Float64Array(n)
    for(let j=0;j<n;j++){
      const z=x(j),d=u[j]**2+v[j]**2
      real[j]=u[j];imag[j]=v[j];potentialEnergy+=dx*potential(z)*d
      kinetic+=((u[j]-(j?u[j-1]:0))**2+(v[j]-(j?v[j-1]:0))**2)/(2*dx)
      if(j===n-1)kinetic+=d/(2*dx)
      rho[j>>1]+=d/2
      mass[z<left?0:z<edge?1:2]+=dx*d
      if(z>=wellStart && z<wellEnd)well+=dx*d
    }
    frames.push({rho,mass,well,real,imag,kinetic,potentialEnergy,totalEnergy:kinetic+potentialEnergy})
  }
  return {end,frames,x:j=>(j+.5-768)/8,frame:t=>frames[Math.round(t*240/end)]}
}
if(typeof module!=='undefined')module.exports={doubleRun,pairT,evolve}
