from concurrent.futures import ThreadPoolExecutor
import csv,gzip,subprocess,os
from pathlib import Path
from tempfile import TemporaryDirectory
os.chdir(Path(__file__).resolve().parent)
with gzip.open('source/degrees.csv.gz','rt') as src,open('degrees.tsv','w') as dst:
    for r in csv.DictReader(src):
        print(int(r['word_hex'],16),*[r[k] for k in ['free_plus_out','free_plus_in','height_plus_out','height_plus_in','fixed_plus_out','fixed_plus_in','all_in','all_out']],file=dst)
with TemporaryDirectory() as tmp:
    exe=tmp+'/r130'
    subprocess.run(['g++','-O3','-std=c++17','run.cpp','-o',exe],check=True)
    def run(arg):subprocess.run([exe,*arg,'50'],check=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(run,[('free','0'),('fixed','0'),('bounce','0'),('random','12801'),('random','12802'),('random','12803')]))
with TemporaryDirectory() as tmp:
    subprocess.run(['g++','-O3','-std=c++17','cycles.cpp','-o',tmp+'/cycles'],check=True)
    subprocess.run([tmp+'/cycles'],check=True)
subprocess.run([__import__('sys').executable,'verify.py'],check=True)
