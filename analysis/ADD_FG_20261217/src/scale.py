from pathlib import Path
with Path('seeds/moreScale.txt').open('w') as f:
 for n in (16,64,256,1024):
    for j,w in enumerate(('304211820','314200821')):
        f.write(f'pad{n}_{j} X 3'+(n-9)*'0'+w[1:]+f' {2*n+32} 1\n')
