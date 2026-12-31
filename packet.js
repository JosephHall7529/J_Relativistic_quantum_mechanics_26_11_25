// Uniform momentum quadrature. Rotate each plane wave by p Δx per sample.
function packet(p0, sigma, t, relativistic, limit) {
  const re = new Float64Array(801), im = new Float64Array(801)
  const dp = 1/(30*sigma), dx = limit/400
  let norm = 0, first = 0, second = 0
  for (let k=-120; k<=120; k++) {
    const p = p0+k*dp, gamma = Math.hypot(1,p)
    const E = p*p/(relativistic ? gamma+1 : 2)
    const v = relativistic ? p/gamma : p
    const weight = Math.exp(-((k/30)**2))
    norm += weight**2
    first += weight**2*v
    second += weight**2*v*v
    const phase = -limit*p-t*E
    let a = weight*Math.cos(phase), b = weight*Math.sin(phase)
    const c = Math.cos(p*dx), s = Math.sin(p*dx)
    for (let j=0; j<re.length; j++) {
      re[j] += a
      im[j] += b
      const next = a*c-b*s
      b = a*s+b*c
      a = next
    }
  }
  const speed = p0===0 ? 0 : first/norm
  const width = Math.sqrt(sigma**2+t*t*(second/norm-speed**2))
  const density = re.map((a,j)=>(a*a+im[j]**2)*dp/(2*Math.PI*norm))
  return {density,speed,width}
}
if (typeof module !== 'undefined') module.exports = packet
