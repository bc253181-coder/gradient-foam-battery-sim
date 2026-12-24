"""多组随机泡沫的压溃统计。用法：python crush_stats.py [--quick]"""
import crush, csv, sys, os, numpy as np
from concurrent.futures import ThreadPoolExecutor
quick='--quick' in sys.argv; seeds=[4] if quick else [1,2,3,4,5,7]; Es=[800.,5000.] if quick else [800.,1500.,2200.,3000.,5000.]
V0=8.; R=.075; os.makedirs('build',exist_ok=True); jobs=[]
for s in seeds:
    p,e=crush.mesh(s)
    jobs+=[(s,E,k,p,e) for E in Es for k in crush.CASES]
def go(j):
    s,E,k,p,e=j; r=crush.run(f'build/{s}_{k}_{int(E)}',p,e,crush.thick(p,e,crush.CASES[k]),R,2*E/V0**2,V0,.006)
    if not isinstance(r,dict): raise RuntimeError(f'{s} {k} {E}: {r}')
    return dict(seed=s,energy_J_m=E,case=k,peak_kN_m=round(r['peakB']/1e3,1),intrusion_mm=round(r['intr'],2))
with ThreadPoolExecutor(max(1,(os.cpu_count() or 2)//2)) as ex: rows=list(ex.map(go,jobs))
fn='build/quick.csv' if quick else 'results/crush.csv'
with open(fn,'w',newline='') as f: w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n'); w.writeheader(); w.writerows(rows)
for E in Es:
    u={r['seed']:r['peak_kN_m'] for r in rows if r['energy_J_m']==E and r['case']=='uni'}
    for k in('hard','soft'):
        a=np.array([100*(r['peak_kN_m']/u[r['seed']]-1) for r in rows if r['energy_J_m']==E and r['case']==k])
        print(f'{E/1e3:.1f} kJ/m  {k}  峰值力相对均质 {a.mean():+.1f}%'+(f' ± {a.std(ddof=1):.1f}' if len(a)>1 else ''))
print('已写入',fn)
