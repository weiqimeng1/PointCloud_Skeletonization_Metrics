# Modification history:
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Execute separately registered observation-stress navigation without tuning clean selection rules.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse,json,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from run_navigation import ROOT,run_environment,choose
from reevaluate_navigation import clean


def resume_or_run(scene,seed,condition):
    path=ROOT/'data/navigation_stress'/condition/f'{scene}_{seed:02}'/'results.json'
    if path.exists():return json.loads(path.read_text())
    return run_environment(scene,seed,condition)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--seeds',type=int,default=6)
    parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    protocol=json.loads((ROOT/'navigation_stress_protocol.json').read_text())
    conditions=[c for c in protocol['conditions'] if c!='clean']
    results=[];start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(resume_or_run,scene,seed,condition):(condition,scene,seed)
            for condition in conditions for scene in protocol['scenes'] for seed in range(args.seeds)}
        for future in as_completed(futures):
            rows=future.result();results.extend(rows)
            print(f'{futures[future]}: {[r.get("branches",0) for r in rows]} branches; {time.perf_counter()-start:.1f}s',flush=True)
    baseline=json.loads((ROOT/'data/navigation_raw.json').read_text())
    results.extend([dict(row,condition='clean') for row in baseline if row['seed']<args.seeds])
    selected=[]
    for condition in protocol['conditions']:
        for scene in protocol['scenes']:
            for seed in range(args.seeds):
                candidates=[r for r in results if r['condition']==condition and r['scene']==scene and r['seed']==seed]
                for method in ['default','enclosure','diagnostic_vector']:
                    row=choose(candidates,method)
                    selected.append(dict(condition=condition,scene=scene,seed=seed,method=method,
                        radius=row['radius'],success=row['success_rate'],failed=row['extraction_failed']))
    for name,records in [('navigation_stress_raw',results),('navigation_stress_selections',selected)]:
        (ROOT/f'data/{name}.json').write_text(json.dumps(clean(records),indent=2,allow_nan=False),encoding='utf8')
    print('DONE',len(results),'candidates including paired clean subset;',len(results)-len([r for r in results if r['condition']=='clean']),'new native extractions',flush=True)


if __name__=='__main__':main()
