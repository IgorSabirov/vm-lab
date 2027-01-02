import csv
import hashlib
import json
import platform
import subprocess
import zipfile
from pathlib import Path
import numpy as np
import matplotlib
from run import OUT,ROOT
from verify import main as verify
from spread import main as spread
from figure import main as figure

def finish(destination):
    spread()
    verify()
    figure()
    fine=list(csv.DictReader((OUT/"refined.csv").open()))
    fine=[x for x in fine if float(x['dx'])==.0025]
    spread_rows=list(csv.DictReader((OUT/"phase_spread.csv").open()))
    df=["# Результаты", "", "Ниже — сферические численные решения для одной начальной оболочки, без независимо добавленного второго профиля.", "",
        "Отношения к чистому фону при той же геометрической постановке импульса. Φ означает фазовый отклик, σ — разброс этого отклика между соседями с вычетом их общего сдвига, n — отклик заполнения. n₀ — отношение среднего заполнения области к фону до импульса; e_max — наибольшее абсолютное отклонение n/n_bg от 1 внутри области. q₀ — отношение плотности заряда в центре слоя к фоновой.",
        "", "|Глубина|Событие|Mt|n₀|e_max|q₀|Φ|σ|n|","|---:|---|---:|---:|---:|---:|---:|---:|---:|"]
    event_label={"initial":"Исходное состояние","up1":"Первый возврат среднего","up2":"Второй возврат среднего","one_unit_match":"Весь участок в полосе ±1% за предыдущую единицу времени"}
    for r in fine:
        v=next(y for y in spread_rows if y['event']==r['event'] and y['dx']==r['dx'] and y['depth']==r['depth'])
        vals=[float(r[k]) for k in ('time','patch_mean','patch_error','q_ratio','phase_both_ratio')]+[float(v['phase_spread_ratio']),float(r['density_both_ratio'])]
        df.append('|'+r['depth']+'|'+event_label[r['event']]+'|'+ '|'.join(f'{x:.6f}' for x in vals)+'|')
    df+=["","Для глубины 0.47 на Δx=0.005 максимум среднего n/n_bg за Mt≤24 составляет %.6f. При отдельной синхронизации по q или по ρ получаются следующие контрольные результаты."%max(np.genfromtxt(OUT/'scan_d0.47_x0.005_s0.csv',names=True,delimiter=',')['mean_density']),
         "","|Событие|Mt|n₀|Φ|n|","|---|---:|---:|---:|---:|"]
    for r in csv.DictReader((OUT/"other_densities.csv").open()):
        if float(r['dx'])==.005:
            df.append("|"+r['event']+"|"+"|".join(f"{float(r[k]):.6f}" for k in ('time','patch_mean','phase_both_ratio','density_both_ratio'))+"|")
    df+=["","Численная точность. В первичном тесте устойчивого заполнения поздний фазовый эффект близок к нулю, а его величина заметно зависит от шага: на сетках 0.04 и 0.02 местами получается и другой знак. Сильнее всего защищены знак при раннем возврате и малый контраст фаз при втором: в обоих случаях его можно сравнить на сетках 0.01, 0.005, 0.0025. Разделение локальной и фоновой фаз импульса важно для величины отклика заполнения. См. полные таблицы.",
        "","На втором возврате заполнение практически однородно в зоне импульса, но заряд в центре отличается от фонового. Поэтому воспроизведена различимость при согласованном заполнении. Для вывода о новом автономном объекте эта проверка недостаточна. Меньший фазовый отклик характеризует сопротивляемость выбранному возмущению. Диссипация, общий запас устойчивости и бессрочная память по этому числу не измерены."]
    (ROOT/'RESULTS.md').write_text('\n'.join(df)+'\n')
    outputs=[*OUT.glob('*.csv'),*OUT.glob('*.json')]
    count=len(list(OUT.glob("probe_*.csv")))
    manifest=dict(upstream_revision="2e84783e74c2d73e9399636cb739705dc0c01caa",upstream_blob="b3014d6d8134fa91869602b29bbf52ee3f19f117",compiler=subprocess.check_output(["g++","--version"],text=True).splitlines()[0],python=platform.python_version(),numpy=np.__version__,matplotlib=matplotlib.__version__,paired_runs=count,detector_rows=count*6*12*61)
    (ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    names=['README.md','RESULTS.md','manifest.json','single_defect_253.png','evolve.cpp','probe.cpp','run.py','other_densities.py','refine.py','audit_slices.py','compare_archive.py','verify.py','spread.py','figure.py','finish.py','execution.log','refine.log','other.log']
    files=[*(ROOT/n for n in names),*sorted(outputs)]
    lines=[f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ROOT)}" for p in files]
    (ROOT/'SHA256SUMS').write_text('\n'.join(lines)+'\n')
    with zipfile.ZipFile(destination,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as dest:
        for p in [*files,ROOT/'SHA256SUMS']: dest.write(p,p.relative_to(ROOT))
    with zipfile.ZipFile(destination) as check:assert check.testzip() is None
    print(manifest,destination.stat().st_size)

if __name__=="__main__":
    import sys
    finish(Path(sys.argv[1]))
