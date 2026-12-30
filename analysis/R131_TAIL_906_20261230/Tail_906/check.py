from pathlib import Path
import tempfile,subprocess,sys,shutil,csv
root=Path(__file__).resolve().parent
def run(*args):subprocess.run([sys.executable,'-B',*args],cwd=root,check=True)
if (root/'SHA256SUMS.json').exists():run('check_manifest.py','verify','.')
run('Nu_906/check_manifest.py','verify','Nu_906')
with tempfile.TemporaryDirectory() as td:
 tmp=Path(td);path=tmp/'report.html'
 run('report.py',path)
 assert path.read_bytes()==(root/'Tail_906.html').read_bytes()
 for file in (root/'results').iterdir():shutil.copyfile(file,tmp/file.name)
 run('summarize.py',tmp)
 for f in (root/'results').iterdir():assert f.read_bytes()==(tmp/f.name).read_bytes()
 if shutil.which('node'):
    js=path.read_text().split('<script>')[1].split('</script>')[0]
    start="""const inputs={pick:{value:'H'},nucl:{selectedIndex:1},chart:{}}, document={getElementById:k=>inputs[k]};"""
    end="""let count=0;
for(const key of Object.keys(measurements))for(let j=0;j<4;j++){
 inputs.pick.value=key;inputs.nucl.selectedIndex=j;const s=paint();
 if(!Number.isFinite(s)||/NaN|undefined|Infinity/.test(inputs.chart.innerHTML))throw Error(key);
 if(key==='H'&&j===1&&Math.abs(s-342.82873184)>1e-6)throw Error('balance');count++}
 if(count!==56)throw Error('selection');console.log(count,'report views verified');"""
    subprocess.run(['node'],input=start+js+end,check=True,text=True)
 else:print('Node not available, skipping script checks')
print('OK')
