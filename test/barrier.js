const assert=require('node:assert/strict')
const scatter=require('../textbook/assets/js/barrier.js')
function close(x,y,tol=1e-10){assert(Math.abs(x-y)<tol, x+' vs '+y)}
assert.throws(()=>scatter(0,1,2),RangeError)
close(scatter(.5,1,2).T,1/Math.cosh(2)**2)
close(scatter(1,1,2).T,1/3)
close(scatter(1+Math.PI**2/8,1,2).T,1)
let count=0
for(const E of [.05,.5,1-1e-9,1,1+1e-9,2,3,5])
for(const V of [0,1,3])
for(const a of [0,.5,2,5]){
  const {R,T,wave}=scatter(E,V,a)
  close(R+T,1)
  if(!V||!a)close(T,1)
  const k=Math.sqrt(2*E),h=1e-6
  for(const x of [-1,0,a/2,a,a+1]){
    const z=wave(x),l=wave(x-h),r=wave(x+h)
    for(let i=0;i<2;i++)close((r[i]-z[i])/h,(z[i]-l[i])/h,3e-5)
    close((z[0]*(r[1]-l[1])-z[1]*(r[0]-l[0]))/(2*h),k*T,1e-7)
  }
  count++
}
console.log(count,'barrier cases passed')
