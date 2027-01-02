const assert=require('node:assert/strict')
const {pairT,doubleRun}=require('../textbook/assets/js/double.js')
const scatter=require('../textbook/assets/js/barrier.js')
for(const k of [.6,1,1.483,2,2.4]){
  assert(Math.abs(pairT(k,2,1,0)-scatter(k*k/2,2,2).T)<1e-10)
  assert(Math.abs(pairT(k,0,1,2)-1)<1e-12)
}
assert(pairT(1.483,2,1,1)>.9999)
assert(pairT(1.483,2,1,1.75)<.03)
for(const gap of [1,1.75]){
  const m=doubleRun(1.483,4,2,1,gap)
  for(const f of m.frames){
    assert(Math.abs(f.mass.reduce((a,b)=>a+b)-1)<1e-9)
    assert(f.well>=0 && f.well<=f.mass[1])
  }
  const peak=Math.max(...m.frames.map(f=>f.well))
  assert(gap===1?peak>.25:peak<.05)
  assert(m.frame(36).well<peak*.1)
  // Late right mass plus half the remaining central population approximates
  // asymptotic transmission for the symmetric, leaking resonance.
  let norm=0,total=0
  for(let i=1;i<=3000;i++){
    const k=i*.001,w=Math.exp(-32*(k-1.483)**2)
    norm+=w;total+=w*pairT(k,2,1,gap)
  }
  const [,inside,right]=m.frame(36).mass
  assert(Math.abs(right+inside/2-total/norm)<.01)
}
console.log('Double barrier checks passed')
