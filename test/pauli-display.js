// DOM/Canvas behaviour smoke test without a browser dependency. Not a visual test.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const dir=__dirname+'/../textbook/experiments/stern_gerlach/';
const html=fs.readFileSync(dir+'pauli.html','utf8'),data=require('../data/generated/pauli-data.js');
const controls={mode:'true',axis:'g',value:'2',diagnostic:'error'},nodes={};
for(const [,id] of html.matchAll(/id="([^"]+)"/g))nodes[id]={value:controls[id]??'',innerHTML:'',textContent:'',handlers:{},addEventListener(e,fn){this.handlers[e]=fn;}};
let images=0;nodes.map.getContext=()=>({createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData:im=>{assert.equal(im.data.length,data.mapN**2*4);images++;}});
vm.runInNewContext(fs.readFileSync(dir+'pauli-display.js','utf8'),{PAULI_JULIA_DATA:data,document:{getElementById:id=>nodes[id]},atob});
assert.match(nodes.metrics.innerHTML,/0\.655947/);assert.match(nodes.convergence.innerHTML,/<circle/);
for(const axis of ['g','bias','t','drift']){nodes.axis.value=axis;nodes.axis.handlers.change();for(const mode of ['true','false']){nodes.mode.value=mode;nodes.mode.handlers.change();for(let i=0;i<9;i++){nodes.value.value=String(i);nodes.value.handlers.input();assert.match(nodes.metrics.innerHTML,/Spin purity/);assert.ok(!nodes.metrics.textContent.includes('No Julia'));assert.match(nodes.scaleValue.textContent,/=/);}}}
for(const diagnostic of ['energy_error','milliseconds','norm_error','error']){nodes.diagnostic.value=diagnostic;nodes.diagnostic.handlers.change();assert.equal((nodes.convergence.innerHTML.match(/<circle/g)||[]).length,18);}
assert.ok(images>70);console.log('All physical selections and diagnostic plots render in DOM/Canvas smoke test');
