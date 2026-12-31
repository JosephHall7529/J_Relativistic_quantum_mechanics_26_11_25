// Match the right-going solution at x=a, then normalise its incident amplitude.
function scatter(E,V,a) {
  if (!(E>0 && V>=0 && a>=0)) throw new RangeError('Require E > 0, V ≥ 0 and a ≥ 0')
  const k=Math.sqrt(2*E), q2=2*(E-V), q=Math.sqrt(Math.abs(q2))
  function basis(d) {
    if (q===0) return [1,d]
    return q2>0 ? [Math.cos(q*d),Math.sin(q*d)/q] :
                  [Math.cosh(q*d),Math.sinh(q*d)/q]
  }
  const [c,s]=basis(-a)
  const b=(k+q2/k)*s/2, h=V*s/k
  const den=c*c+b*b
  const T=1/den, R=h*h/den
  function wave(x) {
    let u,v
    if (x<0) {
      // A exp(ikx) + B exp(-ikx), with A=c+ib and B=ih
      const C=Math.cos(k*x), S=Math.sin(k*x)
      u=c*C+(h-b)*S
      v=c*S+(b+h)*C
    } else if (x<=a) {
      const [C,S]=basis(x-a)
      u=C; v=k*S
    } else {
      u=Math.cos(k*(x-a)); v=Math.sin(k*(x-a))
    }
    return [(u*c+v*b)/den,(v*c-u*b)/den]
  }
  return {T,R,wave}
}
if (typeof module!=='undefined') module.exports=scatter
