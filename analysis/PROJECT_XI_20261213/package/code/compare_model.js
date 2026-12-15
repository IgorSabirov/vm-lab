// Offline unit test of two pure combinatorial functions in the standalone model.
// No browser, web page or DOM. Compare against the 16-state reconstruction.
const fs=require('fs'),path=require('path'),root=path.resolve(__dirname,'..');
const html=fs.readFileSync(path.join(root,'Project_Xi.html'),'utf8');
const block=html.slice(html.indexOf('function orbits('),html.indexOf('function path('));
const {sizes}=Function(block+';return {sizes}')();
const lines=fs.readFileSync(path.join(root,'runs/unit/rules.csv'),'utf8').trim().split(/\r?\n/).slice(1);
const db=new Map(lines.map(line=>{const [b,k,c,w,s]=line.split(',');return [Number(b[0])+2*Number(b[1])+4*Number(b[3])+8*Number(b[2]),[c,Number(s)]]}));
function verify(y){if(!y)throw Error('Mismatch')}
verify(db.size===16);
for(const [m,[c,s]] of db){
  verify(sizes(m)===c);
  let count=0;
  for(let i=0;i<4;i++){
    const dst=m^(1<<i);verify(sizes(dst)===db.get(dst)[0]);
    if(sizes(dst)==='16')count++;
  }
  verify(count===s);
}
console.log('All 16 profiles and 64 forecasts agree. Arithmetic only, no browser test.');
