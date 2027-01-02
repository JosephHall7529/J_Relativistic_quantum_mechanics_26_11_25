// Adapted from the Nuclear_Physics Hermite exercise. n starts at zero.
function oscillatorState(n,x,w){
  const z=Math.sqrt(w)*x
  let prev=0,h=1,norm=(w/Math.PI)**.25
  for(let j=1;j<=n;j++){
    const next=2*z*h-2*(j-1)*prev
    prev=h;h=next;norm/=Math.sqrt(2*j)
  }
  return norm*h*Math.exp(-z*z/2)
}

// Same Dirichlet stencil and state-major layout as SpectrumLab.jl.
// Sturm counts locate each level. Shifted inverse iteration recovers its vector.
function solveStates(V,count=12,N=768,dx=1/16){
  const x=Float64Array.from({length:N},(_,j)=>2+(j+.5-N/2)*dx)
  const potential=x.map(z=>V(z)),b=-.5/(dx*dx),diag=potential.map(v=>v-2*b)
  const energies=[],array=[]
  function pivot(v){return Math.abs(v)<1e-14?-1e-14:v}
  function below(E){
    let d=pivot(diag[0]-E),total=Number(d<0)
    for(let i=1;i<N;i++){
      d=pivot(diag[i]-E-b*b/d)
      if(d<0)total++
    }
    return total
  }
  const low=Math.min(...potential),high=Math.max(...potential)-4*b
  const d=new Float64Array(N)
  for(let n=0;n<count;n++){
    let lo=low,hi=high
    for(let pass=0;pass<54;pass++){
      const mid=(lo+hi)/2
      if(below(mid)>n)hi=mid;else lo=mid
    }
    const E=(lo+hi)/2,shift=E+1e-9
    energies.push(E)
    const v=x.map((_,i)=>Math.sin((i+1)*(n+1)*1.234567)+.35)
    d[0]=pivot(diag[0]-shift)
    for(let i=1;i<N;i++)d[i]=pivot(diag[i]-shift-b*b/d[i-1])
    for(let pass=0;pass<4;pass++){
      for(let i=1;i<N;i++)v[i]-=b*v[i-1]/d[i-1]
      v[N-1]/=d[N-1]
      for(let i=N-2;i>=0;i--)v[i]=(v[i]-b*v[i+1])/d[i]
      for(let j=0;j<n;j++){
        if(E-energies[j]>1e-5)continue
        const dot=v.reduce((sum,y,i)=>sum+y*array[j][i],0)*dx
        for(let i=0;i<N;i++)v[i]-=dot*array[j][i]
      }
      const norm=Math.sqrt(v.reduce((sum,y)=>sum+y*y,0)*dx)
      for(let i=0;i<N;i++)v[i]/=norm
    }
    array.push(v)
  }
  return {x,potential,energies,array,dx}
}
if(typeof module!=='undefined')module.exports={solveStates,oscillatorState}
