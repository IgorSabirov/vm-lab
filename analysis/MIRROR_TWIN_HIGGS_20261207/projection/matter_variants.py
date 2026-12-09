"""One-at-a-time matter-content contrasts on the central (5%) configuration."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from slip_runs import HERE, execute


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native', type=Path)
    parser.add_argument('mass_variant', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    base=(HERE/'inputs/r05_fine.ini').read_text()+'\ntol_perturb_integration = 2e-06\ngauge = synchronous\n'
    xi4=0.19991342499351084/7.4
    temp=(4/11)**(1/3)*xi4**0.25
    cases=[('native',args.native,base),('one_loop_mass',args.mass_variant,base)]
    fine=base.replace('2e-06','4e-07')
    cases.extend([('native_fine',args.native,fine),('one_loop_mass_fine',args.mass_variant,fine)])
    for name,mass,replace in [('relativistic',1e-5,True),('dirac_q',.35,True),
                              ('majorana_q2',2.45,True),('duplicate_q',.35,False)]:
        ini=base.replace('N_ncdm = 0','N_ncdm = 1')
        if replace:
            ini=ini.replace('N_ur = 3.045282515443697',f'N_ur = {3.045282515443697-xi4:.16g}')
        ini+=f'T_ncdm = {temp:.16g}\nm_ncdm = {mass}\ndeg_ncdm = 1\n'
        cases.append((name,args.native,ini))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        status=list(pool.map(lambda row:execute(row[0],row[1].resolve(),args.output,row[2]), cases))
    raise SystemExit(any(status))


if __name__=='__main__':
    main()
