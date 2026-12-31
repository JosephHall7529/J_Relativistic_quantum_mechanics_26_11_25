// One sample per solver cell on [-8,12).
function landscape(name){
  return Float64Array.from({length:320},(_,j)=>{
    const x=(j+.5)/16-8
    switch(name){
      case 'Pair': return (x>=0&&x<1)||(x>=2&&x<3)?2:0
      case 'Well': return Math.abs(x-2)<3?-2:0
      case 'Lattice': return x>=-4&&x<8&&(x+4)%2<.5?1.5:0
      case 'Hill': return 1.25*Math.exp(-((x-2)**2)/8)
      case 'Clear': return 0
      default: throw Error('Unknown landscape')
    }
  })
}
function strokeCells(cells,start,end,radius,erase){
  const steps=Math.max(1,Math.abs(end.j-start.j))
  for(let n=0;n<=steps;n++){
    const j=Math.round(start.j+(end.j-start.j)*n/steps)
    const value=erase?0:start.v+(end.v-start.v)*n/steps
    cells.fill(value,Math.max(0,j-radius),Math.min(320,j+radius+1))
  }
}
function atCell(cells,x){
  return x>=-8&&x<12?cells[Math.floor((x+8)*16)]:0
}
function csvProfile(cells,p,s){
  return 'x,V,p,sigma\n'+Array.from(cells,(v,j)=>[(j+.5)/16-8,v,p,s].join(',')).join('\n')
}
if(typeof module!=='undefined')module.exports={landscape,strokeCells,atCell,csvProfile}
