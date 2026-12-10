# Modification history:
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Evaluate original MATLAB and native L1 graphs on identical saved observations and route queries with explicit sampling and runtime conventions.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse,json,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.io import loadmat
from threadpoolctl import threadpool_limits
from metrics import *
from run_navigation import ROOT,RADIUS,oracle_grid,graph_path,check_path,choose
from reevaluate_navigation import clean

FACTORS=[.01,.02,.04]


def evaluate_environment(task):
    threadpool_limits(1)
    scene,seed,l1_rows=task
    folder=ROOT/'data/navigation'/f'{scene}_{seed:02}'
    geometry=np.load(folder/'geometry.npz')
    surface=geometry['surface'];center=geometry['center'];scale=float(geometry['scale'])
    normalized=(surface-center)*scale;queries=geometry['queries']
    oracle=oracle_grid(geometry['truth'],geometry['truth_edges'])
    surface_h0=h0_diagram(normalized);threshold=original_filter_threshold(normalized)
    input_hash=hashlib.sha256((folder/'original.ply').read_bytes()).hexdigest()
    matlab_folder=ROOT/'data/original_matlab'/f'{scene}_{seed:02}'
    if not (matlab_folder/'report.json').exists():raise RuntimeError('Native MATLAB report missing: '+str(matlab_folder))
    report=json.loads((matlab_folder/'report.json').read_text())
    results=[]

    def evaluate(v,e,method,parameter,default,elapsed,native_points=None):
        phys_v=v/scale+center
        tasks=[check_path(graph_path(phys_v,e,s,g),oracle) for s,g in queries]
        q,t=sample_graph(v,e,32)
        b=summarize_local(legacy_enclosure(normalized,q))
        c_values,reasons=cross_section_centeredness(normalized,q,t,.02*np.linalg.norm(np.ptp(normalized,axis=0)))
        c=summarize_local(c_values)
        _,regular=smoothness(v,e,.15*RADIUS*scale)
        sampled,_=sample_graph(v,e,512)
        db,w1=diagram_distances(surface_h0,h0_diagram(sampled),threshold)
        native_db=None
        if native_points is not None:native_db=diagram_distances(surface_h0,h0_diagram(native_points),threshold)[0]
        over_budget=elapsed>120 if method=='Original MATLAB' else False
        failed=not len(e) or over_budget
        return dict(scene=scene,seed=seed,method=method,parameter=parameter,radius=parameter,
            default=default,input_sha256=input_hash,vertices=len(v),edges=len(e),graph_components=components(v,e),
            extraction_failed=failed,over_budget=over_budget,extraction_seconds=elapsed,
            enclosure=b['mean'],enclosure_fraction=b['fraction'],centredness=c['mean'],
            centredness_fraction=c['fraction'],valid_fraction=c['valid_fraction'],smoothness=regular,
            h0_db_common_graph=db,h0_w1_common_graph=w1,h0_common_point_count=512,
            h0_db_native_pointset=native_db,native_point_count=len(native_points) if native_points is not None else None,
            graph_length=float(np.linalg.norm(phys_v[e[:,1]]-phys_v[e[:,0]],axis=1).sum()) if len(e) else 0.,
            reachable_rate=float(np.mean([r['reachable'] for r in tasks])) if not failed else 0.,
            success_rate=float(np.mean([r['success'] for r in tasks])) if not failed else 0.,tasks=tasks,
            invalid_reasons={reason:reasons.count(reason) for reason in set(reasons)})

    for factor in FACTORS:
        record=next(r for r in report['candidates'] if r['factor']==factor)
        if not record['passed']:
            results.append(dict(scene=scene,seed=seed,method='Original MATLAB',parameter=factor,radius=factor,
                default=factor==.02,input_sha256=input_hash,extraction_failed=True,success_rate=0.,reachable_rate=0.));continue
        data=loadmat(matlab_folder/f'factor_{factor:g}.mat')
        # The two implementations receive exactly the same PLY. Evaluation uses
        # the same high-precision saved observation for both; no independent fit.
        maximum_input_error=float(np.max(np.abs(data['original_points']-normalized)))
        if maximum_input_error>1e-7:raise ValueError('Unexpected native coordinate transform')
        row=evaluate(data['vertices'],data['edges'].astype(int).reshape(-1,2)-1,'Original MATLAB',factor,factor==.02,
            record['contraction_seconds']+record['curve_seconds'],data['contracted_points'])
        row['input_quantization_max_error']=maximum_input_error
        row['matlab_version']=report['info']['matlab_version'];results.append(row)
    for original in l1_rows:
        parameter=original['radius']
        graph_file=folder/f'radius_{parameter:g}'/'graph.npz'
        if original['extraction_failed'] or not graph_file.exists():
            results.append(dict(scene=scene,seed=seed,method='Native L1',parameter=parameter,radius=parameter,
                default=parameter==.075,input_sha256=input_hash,extraction_failed=True,success_rate=0.,reachable_rate=0.));continue
        graph=np.load(graph_file)
        v=(graph['vertices']-center)*scale;e=graph['edges'].astype(int).reshape(-1,2)
        results.append(evaluate(v,e,'Native L1',parameter,parameter==.075,original['elapsed_seconds']))
    return clean(results)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    status=json.loads((ROOT/'data/original_matlab/batch_status.json').read_text())
    if not status.get('finished') or status['completed_environments']!=80:raise RuntimeError('Full native batch is not complete.')
    l1=json.loads((ROOT/'data/navigation_raw.json').read_text())
    tasks=[(scene,seed,[r for r in l1 if r['scene']==scene and r['seed']==seed])
        for scene in ['straight','bend','fork','loop'] for seed in range(20)]
    results=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for rows in pool.map(evaluate_environment,tasks):results.extend(rows)
    selected=[]
    for method in ['Original MATLAB','Native L1']:
        for scene in ['straight','bend','fork','loop']:
            for seed in range(20):
                candidates=[r for r in results if r['method']==method and r['scene']==scene and r['seed']==seed]
                for rule in ['default','shortest_graph','enclosure','centredness','smoothness','diagnostic_vector']:
                    row=next(r for r in candidates if r['default']) if rule=='default' else choose(candidates,rule)
                    selected.append(dict(method=method,scene=scene,seed=seed,rule=rule,parameter=row['parameter'],
                        split='test' if scene in ['fork','loop'] else 'development',success=row['success_rate'],
                        reachable=row['reachable_rate'],extraction_failed=row['extraction_failed']))
    for name,rows in [('matched_methods_raw',results),('matched_methods_selections',selected)]:
        (ROOT/f'data/{name}.json').write_text(json.dumps(clean(rows),indent=2,allow_nan=False),encoding='utf8')
    sources=Path(report_root())
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sources.glob('*.m')}
    (ROOT/'data/matched_methods_provenance.json').write_text(json.dumps(dict(native_source_directory=str(sources),
        native_source_hashes=hashes,candidates=len(results),environments=80,graph_h0_samples=512,
        software_port_substitution=False,matlab=status['matlab_version']),indent=2),encoding='utf8')
    print('DONE',len(results),'same-input method candidates',flush=True)


def report_root():
    report=json.loads((ROOT/'data/original_matlab/straight_00/report.json').read_text())
    return report['info']['source_root']


if __name__=='__main__':main()
