from pathlib import Path
import sys,tarfile,csv,hashlib,io,subprocess
root=Path(sys.argv[1]).resolve()
def send(tar,p,name):
    info=tar.gettarinfo(str(p),name)
    info.uid=info.gid=info.mtime=0;info.uname=info.gname=''
    with p.open('rb') as f:tar.addfile(info,f)
with subprocess.Popen(['zstd','-q','-T3','-9','-f','-o',sys.argv[2]],stdin=subprocess.PIPE) as proc:
 with tarfile.open(fileobj=proc.stdin,mode='w|') as tar:
    for row in csv.DictReader((root/'summary'/'raw_hashes.csv').open()):
        k=row['block'];n=row['filename']
        src=root/('read2' if (root/'read2'/k).is_dir() else 'read')/k/n
        if n=='scored.csv':src=root/'stats'/(k+'.csv')
        send(tar,src,'ADD_FG_raw/'+k+'/'+n)
 proc.stdin.close()
 assert proc.wait()==0
