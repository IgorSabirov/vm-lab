"""Recover the 20-channel phase inputs from frames or a verified copy of the video."""
from pathlib import Path
import argparse
import csv
from hashlib import sha256
import json
import os
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from contextlib import redirect_stdout

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parent
URL = "https://ipfs-3speak.b-cdn.net/ipfs/QmY2iSGFwaESaTxHmg4Q6GgGrkoPcQyzqBZx2TP3MLcNY7"
MP4 = "242d2cc9e5ec479bdcbf0ca8a1874d22d5f3c71b8b41022dcb56b8c9b83c0e96"

def digest(p):
    with open(p, "rb") as f:
        h = sha256()
        for piece in iter(lambda: f.read(1024*1024), b""):
            h.update(piece)
        return h.hexdigest()

def same(a, b):
    h = digest(a)
    print(f"{a.name} {h}", flush=True)
    if h != digest(b):
        raise RuntimeError(f"Byte-level difference: {a} versus {b}")

def camera(tmp, video, fetch):
    if fetch:
        video = tmp / "mes32.mp4"
        with urllib.request.urlopen(URL, timeout=180) as inp, video.open("wb") as f:
            shutil.copyfileobj(inp, f)
    print(f"video {digest(video)}", flush=True)
    if digest(video) != MP4:
        raise RuntimeError("Video hash mismatch")
    for script in ("extract.py", "bobs.py", "readout.py"):
        subprocess.run([sys.executable, "-B", str(ROOT/"camera"/script), str(video)],
                       cwd=tmp, check=True)
    subprocess.run([sys.executable,"-B",str(ROOT/"camera"/"verify_right.py"),str(video),"input/right.csv"],cwd=tmp,check=True)
    subprocess.run([sys.executable,"-B",str(ROOT/"camera"/"extend28.py"),str(video)],cwd=tmp,check=True)
    for name in ("right.csv","edge28.csv"):
        same(tmp/"input"/name,ROOT/"input"/name)
    for name in ("frames.csv", "ticks.csv"):
        same(tmp/name, ROOT/"input"/name)
        shutil.move(tmp/name, tmp/"input"/name)

def subset(tmp, name):
    # Reproduce the FreeRhythm selection. No parent ZIP is needed.
    with (tmp/name).open(newline='') as fi, (tmp/'reference'/name).open('w', newline='') as fo:
        reader = csv.DictReader(fi)
        writer = csv.DictWriter(fo, fieldnames=reader.fieldnames)
        writer.writeheader()
        for r in reader:
            if r['signal']=='w' and r.get('sec','3')=='3' and r.get('model','group') in ('group','both','self'):
                writer.writerow(r)

def derive(tmp):
    # rhythm.py and capture.py are unmodified parent programs. Both use the cwd.
    here = Path.cwd()
    try:
        os.chdir(tmp)
        import rhythm
        import capture
        with open('map.log','w') as out, redirect_stdout(out):
            rhythm.measure()
        for name in ('angles.csv', 'parameters.csv'):
            subset(tmp, name)
        capture.make()
        raw = capture.rows('angles')
        tt = np.arange(3,223,3)
        angles = np.array([capture.snapshot(raw,t) for t in tt])
        measured = abs(np.exp(1j*np.deg2rad(angles)).mean(1))
        with open('video.csv','w',newline='') as f:
            w = csv.writer(f)
            w.writerow(['time','R'])
            w.writerows((t,round(float(r),9)) for t,r in zip(tt,measured))
        for p in ['reference/angles.csv','reference/parameters.csv','standalone/record.json','video.csv']:
            same(tmp/p, ROOT/'reference'/Path(p).name)
        rec = json.loads((tmp/'standalone'/'record.json').read_text())
        print('w, 3s, 90s, both', rec['weights']['90']['both'])
        b = rec['weights']['90']['both'][1]
        print('N=20 kappa', (np.pi/180)*20*b/19)
        print('observed t95', tt[np.flatnonzero(np.convolve((measured>=.95).astype(int),np.ones(5,int),'valid')==5)[0]])
        print('OK')
    finally:
        os.chdir(here)

def board(tmp):
    # The five-second windows are a separate camera diagnostic.
    with (tmp/'board.log').open("w") as out:
        subprocess.run([sys.executable, "-B", str(ROOT/"camera"/"analysis.py")],
                       cwd=tmp/'input', check=True, stdout=out)
    same(tmp/'input'/'windows.csv', ROOT/'reference'/'windows.csv')
    a = np.genfromtxt(tmp/'input'/'windows.csv', delimiter=',', names=True)
    b = a['board_amp_px']
    print("5 s windows, first / last / min / max [px]", b[0],b[-1],b.min(),b.max())
    print("minimum / maximum window centers [s]", a['center_s'][b.argmin()],a['center_s'][b.argmax()])

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    m = ap.add_mutually_exclusive_group()
    m.add_argument('--video',type=Path,help="Local copy of the exact timed video")
    m.add_argument('--fetch',action='store_true',help="Fetch the timed video and verify SHA-256")
    ap.add_argument('--out',type=Path,help="New output directory to retain the rebuilt inputs")
    a = ap.parse_args()
    if a.out and a.out.exists():
        ap.error("--out must be a new directory")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for d in ('input','reference','standalone'):
            (tmp/d).mkdir()
        if a.video or a.fetch:
            camera(tmp, a.video.resolve() if a.video else None, a.fetch)
        else:
            for name in ('frames.csv', 'ticks.csv','right.csv','edge28.csv'):
                shutil.copyfile(ROOT/'input'/name, tmp/'input'/name)
        board(tmp)
        derive(tmp)
        with (tmp/"probe.log").open("w") as log:
            for script in ["unseen.py","events28.py","audit.py"]:
                subprocess.run([sys.executable,"-B",str(ROOT/script)],cwd=tmp,check=True,stdout=log)
            subprocess.run([sys.executable,"-B",str(ROOT/"camera"/"compare.py")],cwd=tmp/"input",check=True,stdout=log)
        for name in ("comparison","phase","drift","controls","periods","peaks","right_phase"):
            same(tmp/"input"/(name+".csv"),ROOT/"reference"/(name+".csv"))
        for name in ("audit28","events28","probe28","probe28_angles","support28"):
            same(tmp/(name+".csv"),ROOT/"reference"/(name+".csv"))
        print("OK: all reference tables and channel (2,8)")
        if a.out:
            a.out.mkdir(parents=True,exist_ok=False)
            for name in ("input","reference"):
                shutil.copytree(tmp/name,a.out/name)
            for res in (ROOT/"reference").iterdir():
                if res.name=="record.json": src=tmp/"standalone"/res.name
                elif (tmp/"input"/res.name).exists():src=tmp/"input"/res.name
                elif (tmp/"reference"/res.name).exists():src=tmp/"reference"/res.name
                else:src=tmp/res.name
                shutil.copyfile(src,a.out/"reference"/res.name)
if __name__ == '__main__':
    main()
