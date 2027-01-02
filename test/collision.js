const assert=require('node:assert/strict')
const collision=require('../textbook/chapters/02-wave-packets/collision.js')
for(const [p,s,V,a] of [[1.5,3,1.1,1.25],[1.25,4,1.6,.75],[1.5,4,1.125-Math.PI**2/18,3],[1.5,3,0,1.25],[1,2,3,4],[2,2,3,4]]){
  const m=collision(p,s,V,a)
  assert(m.below<=m.transmission && m.transmission<=1+1e-12)
  for(const fraction of [0,.25,.48,.75,1]){
    const t=m.end*fraction,{rho,mass}=m.frame(t)
    assert(Math.abs(mass.reduce((x,y)=>x+y)-1)<1e-5)
    if(!fraction)assert(mass[0]>.9999)
    if(fraction===1 && p===1.5 && s===3)assert(Math.abs(mass[2]-m.transmission)<1e-4)
    if(V===0){
      const w=Math.hypot(s,t/(2*s))
      rho.forEach((y,j)=>assert(Math.abs(y-Math.exp(-.5*((m.x(j)+20-p*t)/w)**2)/(Math.sqrt(2*Math.PI)*w))<1e-8))
    }
  }
}
console.log('30 scattering frames passed')
