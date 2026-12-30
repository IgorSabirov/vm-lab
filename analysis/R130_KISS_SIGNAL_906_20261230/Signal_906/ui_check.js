const fs=require("fs"),vm=require("vm"),assert=require("assert");
const html=fs.readFileSync(__dirname+"/REPORT.html",'utf8');
const el={};
for(const a of html.matchAll(/id="([^"]+)"/g)){assert(!el[a[1]]);el[a[1]]={setAttribute(k,v){this[k]=v}}}
el.sensor.value='H0';el.size.value='all';el.goal.value='no_exit';
const document={getElementById:id=>el[id]};
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document});
const rows=fs.readFileSync(__dirname+'/data/performance.csv','utf8').trim().split('\n').slice(1);
for(const line of rows){
 const [s,d,p,y,n,u,a,b,c,e]=line.split(',');
 el.size.value=d;el.sensor.value=p;el.goal.value=y;el[+s<0?'minus':'plus'].onclick();
 const read=id=>el[id].textContent.replace(/\D/g,'');
 assert.deepStrictEqual(['tp','fp','fn','tn'].map(read),[a,b,c,e]);
 assert.equal(+n,+a+(+b)+(+c)+(+e));assert.equal(+u,+a+(+b));
 assert(!/undefined|NaN/.test(el.rates.textContent));
}
assert.equal(rows.length,192);
console.log('Checked 192 combinations of direction, size, predictor and outcome against performance.csv');
