const assert=require('node:assert/strict');
const {pairState}=require('../textbook/chapters/06-exchange/exchange.js');
for(const kind of ['distinguishable','boson','fermion'])for(const a of [1,2])for(const b of [1,2]){
 if(kind==='fermion'&&a===b){assert.equal(pairState(1,2,a,b,6,kind),null);continue;}
 let norm=0,N=100,L=6;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
 const x=L*(i+.5)/N,y=L*(j+.5)/N,v=pairState(x,y,a,b,L,kind);
 norm+=v*v*(L/N)**2;
 if(kind!=='distinguishable')assert.ok(Math.abs(v-(kind==='boson'?1:-1)*pairState(y,x,a,b,L,kind))<1e-12);
 if(kind==='fermion'&&i===j)assert.equal(v,0);
 }
 assert.ok(Math.abs(norm-1)<1e-12);
}
console.log('Exchange tests passed');
