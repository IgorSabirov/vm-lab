"""Refine the late-tick test at 85 mm on half a beat and at 70 mm with yaw blocked."""
from concurrent.futures import ThreadPoolExecutor
from check_packet import measure
from single_channel import main as single_main
from spectrum import root
import csv
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool, (root/'data'/'nonlinear_refined.csv').open('w') as stream:
        writer=None
        for group in pool.map(measure,[(85,s,27,19200,.05) for s in (-1,1)]):
            if writer is None:writer=csv.DictWriter(stream,fieldnames=group[0]);writer.writeheader()
            writer.writerows(group)
    single_main(19200)
