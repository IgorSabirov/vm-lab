// Optional Node test for the embedded scripts. No network or rendering engine.
const html = require("fs").readFileSync(__dirname+"/ClockSplit_906.html","utf8");
const elements={};
for (let m of html.matchAll(/\bid="([^"]+)"/g)) elements[m[1]]={};
for (let [k,v] of Object.entries({word:'2330',sign:'1',la:'S',lb:'G',example:'0'}))elements[k].value=v;
const document={getElementById:id=>elements[id]};
const tests=`
let n=0;
for (let key in curves) {
 [el('word').value,el('sign').value]=key.split('/');
 for (let a of "FYVXSG")for(let b of "FYVXSG"){
    el('la').value=a;el('lb').value=b;render();n++;
    const h=el('curve').innerHTML;
    if(/undefined|NaN|Infinity/.test(h)||h.split('<polyline').length!==3)throw Error(key);
    if(!el('lhs').textContent.endsWith('= '+curves[key][a].y[256])||!el('rhs').textContent.endsWith('= '+curves[key][b].y[256]))throw Error('length');
 }
}
if(n!==504||examples.length!==11)throw Error('count');
for (let i=0;i<examples.length;i++){
  el('example').value=String(i);show();
  if(/undefined|NaN|Infinity/.test(el('records').innerHTML)||!el('records').innerHTML.includes('κ = '+examples[i].truth)) throw Error('event');
}
if(String(examples[9].T.times)!==String(examples[10].T.times)||examples[9].E.times[1]!==52||examples[10].E.times[1]!==83)throw Error("alias");
console.log(n+' chart combinations, '+examples.length+' pairs, OK');
`;
eval(html.split("<script>")[1].split("</script>")[0]+tests);
