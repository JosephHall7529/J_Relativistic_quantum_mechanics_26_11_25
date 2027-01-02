const assert=require('node:assert/strict')
const prepare=require('../textbook/chapters/05-oscillator/evolution.js')
const packet=prepare(-2,1),pair=prepare(0,0,[0,2,.5,0])
assert(packet.kept>.999999)
for(const m of [packet,pair]){
  const initial=m.frame(0)
  for(let j=0;j<=32;j++){
    const t=j*Math.PI/16,f=m.frame(t)
    assert(Math.abs(f.rho.reduce((s,y)=>s+y*m.dx,0)-1)<1e-10)
    if(m===packet){
      assert(Math.abs(f.mean+2*Math.cos(t)-Math.sin(t))<1e-5)
      assert(Math.abs(f.spread-Math.SQRT1_2)<1e-5)
    }else assert(Math.abs(f.mean)<1e-10)
    if(j===32)for(const k of ['re','im'])assert(f[k].every((y,i)=>Math.abs(y+initial[k][i])<1e-10))
  }
}
assert(pair.frame(0).spread>pair.frame(Math.PI/2).spread)
console.log('Oscillator motion checks passed')
