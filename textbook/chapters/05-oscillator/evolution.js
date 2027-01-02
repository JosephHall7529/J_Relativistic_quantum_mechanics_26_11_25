if(typeof module!=="undefined")var oscillatorState=require("../../assets/js/spectrum.js").oscillatorState
// Project a displaced ground state onto the first 15 notebook modes (ω=1).
function prepare(x0,p0,pair=null){
  const dx=.025,x=Float64Array.from({length:801},(_,i)=>i*dx-10)
  const modes=Array.from({length:15},(_,n)=>x.map(z=>oscillatorState(n,z,1)))
  const gaussian=x.map(z=>oscillatorState(0,z-x0,1))
  const coeff=modes.map((v,n)=>{
    if(pair){
      const [a,b,w,phi]=pair
      if(a===b)throw Error('Choose distinct levels')
      if(n===a)return [Math.sqrt(1-w),0]
      return n===b?[Math.sqrt(w)*Math.cos(phi),Math.sqrt(w)*Math.sin(phi)]:[0,0]
    }
    let re=0,im=0
    x.forEach((z,i)=>{
      const f=dx*v[i]*gaussian[i]
      re+=f*Math.cos(p0*z);im+=f*Math.sin(p0*z)
    })
    return [re,im]
  })
  const kept=coeff.reduce((s,[u,v])=>s+u*u+v*v,0)
  const weights=coeff.map(([u,v])=>(u*u+v*v)/kept)
  function frame(t){
    const re=new Float64Array(x.length),im=new Float64Array(x.length)
    coeff.forEach(([u,v],n)=>{
      if(!u&&!v)return
      const angle=(n+.5)*t,c=Math.cos(angle)/Math.sqrt(kept),s=Math.sin(angle)/Math.sqrt(kept)
      const a=u*c+v*s,b=v*c-u*s
      modes[n].forEach((y,i)=>{re[i]+=a*y;im[i]+=b*y})
    })
    const rho=re.map((y,i)=>y*y+im[i]*im[i])
    const mean=rho.reduce((s,y,i)=>s+y*x[i]*dx,0)
    const spread=Math.sqrt(rho.reduce((s,y,i)=>s+y*(x[i]-mean)**2*dx,0))
    return {rho,re,im,mean,spread}
  }
  return {x,dx,weights,kept,frame}
}
if(typeof module!=='undefined')module.exports=prepare
