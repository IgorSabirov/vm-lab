"""Recreate the two original ZIP containers using member bytes and headers only."""
import base64, hashlib, json, os, struct, subprocess, sys, tempfile, zipfile, zlib
from pathlib import Path
HERE=Path(__file__).resolve().parent

def sha(data):
    return hashlib.sha256(data).hexdigest()

def pack(which,root,target):
    recipe=json.loads(zlib.decompress(base64.b64decode((HERE/'packing'/f'{which}.headers').read_bytes())))
    archive=bytearray()
    with tempfile.TemporaryDirectory() as tmp:
        if which=='transfer':
            # Info-ZIP 3.0 is the original compressor for the outer container.
            name=Path(tmp)/'compressed.zip'
            subprocess.run(['zip','-q','-6','-X',str(name),'-@'],cwd=root,check=True,
                           input=''.join(n+'\n' for n,_,_,m,_ in recipe['files'] if m).encode())
            deflated=name.read_bytes()
            with zipfile.ZipFile(name) as z:
                index={item.filename:item for item in z.infolist()}
        for n,header,size,method,digest in recipe['files']:
            data=b'' if n.endswith('/') else (root/n).read_bytes()
            if sha(data)!=digest: raise ValueError('member mismatch '+n)
            archive+=base64.b64decode(header)
            if not method: payload=data
            elif which=='pair':
                c=zlib.compressobj(9,8,-15)
                payload=c.compress(data)+c.flush()
            else:
                f=index[n];d=f.header_offset
                i=d+30+sum(struct.unpack_from('<HH',deflated,d+26))
                payload=deflated[i:i+f.compress_size]
            if len(payload)!=size: raise ValueError(f'compressed size {n}: {len(payload)} vs {size}, zlib {zlib.ZLIB_RUNTIME_VERSION}')
            archive+=payload
        archive+=base64.b64decode(recipe['footer'])
    if sha(archive)!=recipe['sha256']:raise ValueError('ZIP mismatch '+which)
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_bytes(archive)
    print(sha(archive),target.name,flush=True)
if __name__=='__main__':
    pack(sys.argv[1],Path(sys.argv[2]).resolve(),Path(sys.argv[3]).resolve())
