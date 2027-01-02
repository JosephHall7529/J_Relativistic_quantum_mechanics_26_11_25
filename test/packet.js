const assert = require('node:assert/strict')
const packet = require('../textbook/assets/js/packet.js')
for (const p of [-2,0,1.5,2]) for (const s of [1,2,4]) for (const t of [0,5,10]) {
  const a = packet(p,s,t,false,48), b = packet(p,s,t,true,48)
  assert(Math.abs(b.speed)<1)
  if (t===0) assert.deepEqual(a.density,b.density)
  if (t>0) assert(b.width<a.width)
  for (const model of [a,b]) {
    let mass=0, mean=0, variance=0
    model.density.forEach((y,j)=>{
      const x=(j-400)*.12
      mass+=y*.12
      mean+=x*y*.12
      variance+=(x-model.speed*t)**2*y*.12
      if (model===a) {
        const w=Math.hypot(s,t/(2*s))
        const exact=Math.exp(-.5*((x-p*t)/w)**2)/(Math.sqrt(2*Math.PI)*w)
        assert(Math.abs(y-exact)<1e-7)
      }
    })
    assert(Math.abs(mass-1)<1e-6)
    assert(Math.abs(mean-model.speed*t)<1e-5)
    assert(Math.abs(Math.sqrt(variance)-model.width)<1e-5)
  }
}
console.log('36 packet configurations passed')
