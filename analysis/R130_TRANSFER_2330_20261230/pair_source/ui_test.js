// Node.js optional test for embedded data and all data selectors, without a rendering engine.
const html=require("fs").readFileSync(__dirname+'/PairClock_906.html','utf8');
const elements={};
for(const r of html.matchAll(/\bid="(.*?)"/g))elements[r[1]]={value:r[1]==='word'?'2330':'0',setAttribute(){},clientWidth:350};
const document={getElementById:id=>elements[id]},window={};
const test=`
let samples=0;
for(const z of words)for(let s of [1,-1]){
 $('word').value=z;
 sign=s;
 show();
 for(let j=0;j<d.contacts.length;j++){
  $('pair').value=j;
  pair();
  for(let t=0;t<d.contacts[j].length;t++){
    $('ph').value=t;ph();
    let [a,b,m]=d.contacts[j][t],v=d.duration_slope;
    let ts=Array.from($('aph').innerHTML.matchAll(/<span>([0-9]+)/g),x=>Number(x[1]));
    if(ts.length!==3||ts[2]-2*ts[1]+ts[0]!=v||Math.abs(v/d.passages_per_pair**2-value(d.kappa))>1e-12)throw Error("phase");
    samples++;
  }
  for(let t=0;t<d.raw[j].length-2;t++){
    $('raw').value=t;raw();
    if($('araw').innerHTML.includes('NaN'))throw Error("raw");
  }
  if($('plot').innerHTML.includes('NaN'))throw Error("plot");
 }
}
console.log("All phases",samples,"OK");
`;
eval(html.split('<script>')[1].split('</script>')[0]+test);
