from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
root=Path(__file__).resolve().parent
with TemporaryDirectory() as tmp:
    binary=tmp+'/r130pop'
    subprocess.run(['g++','-std=c++17','-O3','population.cpp','-o',binary],cwd=root,check=True)
    tasks=[('free',0),('bounce',0),('prefix',8),*(('random',seed) for seed in range(12801,12817))]
    def run(arg):subprocess.run([binary,arg[0],str(arg[1])],cwd=root,check=True)
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run,tasks))
