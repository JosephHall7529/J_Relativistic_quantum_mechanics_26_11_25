// Cross-language check: not a production solver. Compare against generated Julia values.
const assert=require('node:assert/strict');
const {solve}=require('../experiments/stern_gerlach/pauli.js');
const d=require('../experiments/stern_gerlach/pauli-data.js');
assert.equal(d.cases.length,66);
let max=0;
for(const c of d.cases){
  const r=solve({n:d.n,L:d.L,steps:d.steps,g:c.g,bias:c.bias,t:c.t,drift:c.drift,transverse:c.transverse});
  for(const key of ['norm','purity','P','zu','zd']){const err=Math.abs(r[key]-c[key]);max=Math.max(max,err);assert.ok(err<1e-9,`${key}: ${err}`);}
  for(let i=0;i<d.n;i++)for(const key of ['up','down'])assert.ok(Math.abs(r[key][i]/r.dx-c[key][i])<1e-9);
  assert.equal(Buffer.from(c.map,'base64').length,2*d.mapN**2);
}
for(const [method,order] of [['lie',1],['strang',2],['yoshida',4]]){
  const last=d.convergence.time.filter(r=>r.method===method).at(-1);
  assert.ok(Math.abs(last.order-order)<.1);
}
console.log(`All ${d.cases.length} Julia cases agree with independent JavaScript: maximum diagnostic difference ${max}`);
