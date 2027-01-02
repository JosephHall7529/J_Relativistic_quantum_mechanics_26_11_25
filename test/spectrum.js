const assert=require('node:assert/strict')
const {solveStates,oscillatorState}=require('../textbook/assets/js/spectrum.js')
const {landscape,atCell}=require('../textbook/assets/js/landscape.js')
for(const mode of ['Oscillator','Well','Pair','Clear','Lattice']){
 const cells=mode==='Oscillator'?null:landscape(mode)
 const {x,dx,energies,array,potential}=solveStates(z=>cells?atCell(cells,z):z*z/2)
 if(mode==='Well')assert.equal(energies.filter(E=>E<0).length,4)
 if(mode==='Pair')assert(energies[0]>0)
 for(const [n,v] of array.entries()){
   const dot=u=>dx*v.reduce((s,y,i)=>s+y*u[i],0)
   assert(Math.abs(dot(v)-1)<1e-10)
   for(let j=0;j<n;j++)assert(Math.abs(dot(array[j]))<1e-7)
   const residual=v.map((y,i)=>(potential[i]-energies[n])*y+(2*y-(v[i-1]||0)-(v[i+1]||0))/(2*dx*dx))
   assert(Math.max(...residual.map(Math.abs))<1e-7)
   if(!cells){
     assert(Math.abs(energies[n]-n-.5)<.04)
     assert(Math.abs(dot(x.map(z=>oscillatorState(n,z,1))))>.999)
   }
 }
 console.log(mode,energies.slice(0,4))
}
