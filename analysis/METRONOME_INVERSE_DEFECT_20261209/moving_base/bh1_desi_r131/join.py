"""Combine the finite cutting ensemble with supplied cosmological profile minima."""
import argparse
import csv
import hashlib
import io
import json
from fractions import Fraction as F
from math import exp, sqrt
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
CUTS = HERE / 'cuts.csv'
RADIATION_SHA256 = '7ba2510fba48a3026101e6bda6ad186a4787a86079a08bc59d6bf2e12c68602f'


def mechanical_counts():
    with CUTS.open() as f:
        rows = list(csv.DictReader(f))
    result = {}
    for row in rows:
        key = row['word'], int(row['cut']), int(row['j'])
        if row['readout'] == 'one_period':
            assert row['output'] == '0000'
        if row['readout'] == 'final_settled':
            assert key not in result and row['output'] in ('0000', '0001')
            result[key] = row['input'], int(row['output'][-1])
    assert len(result) == 384
    return result


def combine(escapes):
    source = escapes.read_bytes()
    assert hashlib.sha256(source).hexdigest() == RADIATION_SHA256
    quantum = json.loads(source)
    mechanical = mechanical_counts()
    cut_rows = []
    summary = {}
    for name, word in quantum['words'].items():
        runs = {r['first_site']:r for r in quantum['runs'][name]}
        assert len(word) == len(runs) == 24
        yields, risks = [], []
        for i in range(24):
            motif = (word + word)[i:i+4]
            observed = [mechanical[name, i, j] for j in range(8)]
            assert all(s == motif for s, _ in observed)
            slips = sum(lost for _,lost in observed)
            escaped = runs[i]['escaped']
            assert escaped == len(runs[i]['left_steps']) + len(runs[i]['right_steps'])
            risks.append(F(slips, 8))
            yields.append(escaped)
            cut_rows.append([name, i, motif, slips, 8, escaped])
        p = mean(risks)
        avg = F(sum(yields), len(yields))
        joint = sum(s*e for s,e in zip(risks, yields)) / 24
        cov = joint - p*avg
        var_s = mean((s-p)**2 for s in risks)
        var_e = mean((e-avg)**2 for e in yields)
        summary[name] = dict(
            q_2121=F(sum((word+word)[i:i+4]=='2121' for i in range(24)),24),
            p_late=p, mean_bits=avg, full_release_over_photons=avg/24,
            mean_bits_times_loss=joint, covariance_cut=cov,
            pearson_cut=float(cov)/sqrt(float(var_s*var_e)),
            bits_given_loss=joint/p, bits_given_return=(avg-joint)/(1-p),
            loss_gated_over_photons=joint/24)
    return cut_rows, summary


def profile_contrasts():
    with (HERE/'profiles.csv').open() as f:
        table = list(csv.DictReader(f))
    assert len(table) == 12
    cases = {(r['mode'],r['grid'],r['case']):r for r in table}
    assert len(cases) == 12
    outputs = []
    for mode in ('noee','lowee'):
        for grid in ('archive','fine'):
            back,a,b = (cases[mode,grid,c] for c in ('control_control','pulse_A','pulse_B'))
            def delta(key): return float(b[key])-float(a[key])
            chi = delta('chi2')
            parts = {k:delta(k) for k in ('Planck','ACT','DESI13','lowE')}
            assert abs(sum(parts.values())-chi) < 1e-9
            outputs.append(dict(low_ee_mode=mode, grid=grid,
                                H0_background=float(back['H0']),H0_A=float(a['H0']),H0_B=float(b['H0']),
                                H0_B_minus_A=delta('H0'),N_eff_B_minus_A=delta('Neff'),
                                chi2_B_minus_A=chi,Lmax_B_over_A=exp(-chi/2),
                                chi2_A_minus_background=float(a['delta_chi2']),
                                chi2_B_minus_background=float(b['delta_chi2']),terms_B_minus_A=parts))
    return outputs


def main():
    p = argparse.ArgumentParser()
    p.add_argument('radiation_json',type=Path)
    p.add_argument('--out',type=Path,default=HERE)
    args = p.parse_args()
    cut_rows, summary = combine(args.radiation_json)
    args.out.mkdir(exist_ok=True,parents=True)
    with (args.out/'paired_cuts.csv').open('w',newline='') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(('word','cut','first_four','late_slips','phases','escaped_bits'))
        w.writerows(cut_rows)
    (args.out/'comparison.json').write_text(json.dumps(dict(by_word=summary,
            fits=profile_contrasts()),default=str,indent=2)+'\n')


if __name__ == '__main__':
    main()
