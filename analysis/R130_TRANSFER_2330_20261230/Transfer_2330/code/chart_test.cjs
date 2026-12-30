// Test all data and event handlers without a network or a browser.
// With an optional output path, save the default plot as SVG.
const fs = require("fs"), vm = require("vm"), path = require("path"), assert = require("assert");
const repo = path.resolve(__dirname,".."),html = fs.readFileSync(path.join(repo,"Transfer_2330.html"),"utf8");
const script=html.split('<script>')[1].split('</script>')[0];
const els = Object.fromEntries([...html.matchAll(/id="(\w+)"/g)].map(m=>[m[1],{}]));
els.time.value='1048576';els.word.value='odd';
for (let key of ['m1','m2','mark']) els[key]={setAttribute(k,v){this[k]=v}};
const vmctx={document:{getElementById:key=>els[key]}};
vm.runInNewContext(script+'\nthis.series=data;',vmctx);
let picture=els.chart.innerHTML;
for(let key of ['m1','m2','mark']) {
 const attrs=Object.entries(els[key]).filter(([k,v])=>typeof v==='number').map(([k,v])=>k+'="'+v+'"').join(' ');
 picture=picture.replace('id="'+key+'"','id="'+key+'" '+attrs);
}
if(process.argv[2])fs.writeFileSync(process.argv[2],'<svg width="1100" height="564" viewBox="0 0 550 282" xmlns="http://www.w3.org/2000/svg"><rect width="550" height="282" fill="white"/><style>text{font-family:DejaVu Sans;font-size:16px;fill:#354966}</style>'+picture+'</svg>');
let checks=0;
for(const [k,d]of Object.entries(vmctx.series)){
  els.word.value=k;els.word.onchange();
  assert(!/NaN|undefined/.test(els.chart.innerHTML));
  assert.strictEqual((els.chart.innerHTML.match(/polyline/g)||[]).length,2);
  for(let i=1;i<=2;i++){
   const vals=fs.readFileSync(path.join(repo,'runs','direct',k+'_'+(i===1?'forward':'reverse')+'.csv'),'utf8').trim().split(/\r?\n/).slice(1).map(row=>row.split(',').map(Number));
   assert.strictEqual(JSON.stringify(vals),JSON.stringify(d[i]));
   for(const j of [0,1,Math.floor(vals.length/2),vals.length-1]){
    for(const t of [vals[j][0],(vals[j+1]?.[0]||1048577)-1]){
     els.time.value=String(t);els.time.oninput();
     assert.strictEqual(+els['u'+i].textContent.replace(/\s/g,''),vals[j][1]);checks++;
    }
   }
  }
}
console.log('Exact checks of raw event files: 14. Sampled value checks in JS: '+checks+'. All passed.');
