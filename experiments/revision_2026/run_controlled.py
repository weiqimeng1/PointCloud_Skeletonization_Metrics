# Modification history:
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add reviewer-driven controlled validation, reproducible figures, and performance evaluation.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('MKL_NUM_THREADS','1')
import argparse, json, time, csv, sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from threadpoolctl import threadpool_limits
from metrics import *
from geometry import *

ROOT=Path(__file__).resolve().parent
CONFIG=json.loads((ROOT/'protocol.json').read_text())


def clean_json(obj):
    if isinstance(obj,dict):return {k:clean_json(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):return [clean_json(v) for v in obj]
    if isinstance(obj,np.ndarray):return clean_json(obj.tolist())
    if isinstance(obj,(float,np.floating)):return float(obj) if np.isfinite(obj) else None
    if isinstance(obj,np.integer):return int(obj)
    return obj


def run_seed(seed):
    threadpool_limits(1)
    rng=np.random.default_rng(seed)
    surface=cylinder_surface(rng,CONFIG['surface_points'])
    reference,edges=line_skeleton(CONFIG['graph_vertices'])
    scale=1.6/np.ptp(surface,axis=0).max()
    origin=(surface.max(axis=0)+surface.min(axis=0))/2
    transform=lambda x:(x-origin)*scale
    clean=transform(surface)
    base=transform(reference)
    diagonal=np.linalg.norm(np.ptp(clean,axis=0))
    threshold=original_filter_threshold(clean)
    base_h0=h0_diagram(base)
    surface_h0=h0_diagram(clean)
    records=[]

    def evaluate(family,kind,level,po,vertices,graph_edges,diag=None):
        query,tangent=sample_graph(vertices,graph_edges,CONFIG['evaluation_samples'])
        enclosure=legacy_enclosure(po,query)
        centered,reasons=cross_section_centeredness(po,query,tangent,.02*diagonal)
        point_diag=h0_diagram(vertices)
        current_threshold=original_filter_threshold(po)
        db,w1=diagram_distances(surface_h0 if diag is None else diag,point_diag,current_threshold)
        baseline_db,_=diagram_distances(base_h0,point_diag,0.)
        legacy_s,revised_s=smoothness(vertices,graph_edges,.15*scale)
        beta,center=summarize_local(enclosure),summarize_local(centered)
        row=dict(seed=seed,family=family,condition=kind,level=level,
            h0_db=db,h0_w1=w1,h0_baseline_db=baseline_db,
            h0_threshold=current_threshold,h0_selected_surface_bars=int(np.sum((surface_h0 if diag is None else diag)[:,1]>=current_threshold)),
            h0_selected_skeleton_bars=int(np.sum(point_diag[:,1]>=current_threshold)),
            enclosure_mean=beta['mean'],enclosure_fraction=beta['fraction'],
            centredness_mean=center['mean'],centredness_fraction=center['fraction'],
            centredness_valid_fraction=center['valid_fraction'],
            smoothness_legacy=legacy_s,smoothness_revised=revised_s,
            graph_components=components(vertices,graph_edges),surface_points=len(po),
            beta_local=enclosure,c_local=centered,c_invalid_reasons=reasons,
            queries=query,vertices=vertices,edges=graph_edges)
        records.append(row)

    for kind,levels in CONFIG['defects'].items():
        # A single jitter realization is scaled at different magnitudes (paired dose response).
        for level in levels:
            vertices,e=corrupt(reference,edges,kind,level,np.random.default_rng(10000+seed))
            evaluate('defect',kind,level,clean,transform(vertices),e)
    for count in CONFIG['observations']['density']:
        # Nested samples; original cloud and skeleton remain unchanged in their own frames.
        idx=np.random.default_rng(20000+seed).permutation(len(clean))[:count]
        po=clean[idx]
        evaluate('observation','density',count,po,base,edges,h0_diagram(po))
    noise=np.random.default_rng(30000+seed).normal(size=surface.shape)
    for sigma in CONFIG['observations']['noise']:
        po=transform(surface+sigma*noise)
        evaluate('observation','noise',sigma,po,base,edges,h0_diagram(po))
    angle=np.mod(np.arctan2(surface[:,1],surface[:,0]),2*np.pi)
    for fraction in CONFIG['observations']['missing_sector']:
        po=clean[angle>=fraction*2*np.pi]
        evaluate('observation','missing_sector',fraction,po,base,edges,h0_diagram(po))
    return clean_json(records)


def summarize(records):
    scalar=['h0_db','h0_w1','h0_baseline_db','enclosure_mean','enclosure_fraction',
        'centredness_mean','centredness_fraction','centredness_valid_fraction',
        'smoothness_legacy','smoothness_revised','graph_components']
    groups={}
    for row in records:groups.setdefault((row['family'],row['condition'],row['level']),[]).append(row)
    summary=[]
    for (family,condition,level),rows in sorted(groups.items()):
        r={'family':family,'condition':condition,'level':level,'n_trials':len(rows)}
        baselevel=1024 if condition=='density' else 0
        baseline={x['seed']:x for x in groups.get((family,condition,baselevel),[])}
        for name in scalar:
            vals=np.array([x[name] if x[name] is not None else np.nan for x in rows],float)
            good=vals[np.isfinite(vals)]
            r[name+'_n_valid_trials']=len(good)
            r[name+'_mean']=float(good.mean()) if len(good) else None
            r[name+'_sd']=float(good.std(ddof=1)) if len(good)>1 else None
            delta=[x[name]-baseline[x['seed']][name] for x in rows
                   if x['seed'] in baseline and x[name] is not None and baseline[x['seed']][name] is not None]
            r[name+'_delta_mean']=float(np.mean(delta)) if delta else None
        summary.append(r)
    return summary


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--seeds',type=int,default=20)
    parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    data=ROOT/'data';data.mkdir(exist_ok=True)
    start=time.perf_counter()
    records=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(run_seed,seed):seed for seed in range(args.seeds)}
        for future in as_completed(futures):
            result=future.result();seed=futures[future];records.extend(result)
            (data/f'controlled_seed_{seed:02}.json').write_text(json.dumps(result),encoding='utf-8')
            print(f'seed {seed} done: {len(result)} cases; {time.perf_counter()-start:.1f}s',flush=True)
    records.sort(key=lambda x:(x['seed'],x['family'],x['condition'],x['level']))
    (data/'controlled_raw.json').write_text(json.dumps(records),encoding='utf-8')
    result=summarize(records)
    with (data/'controlled_summary.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    (data/'run_metadata.json').write_text(json.dumps(dict(seeds=args.seeds,workers=args.workers,
        elapsed_seconds=time.perf_counter()-start,python=sys.version,numpy=np.__version__),indent=2),encoding='utf-8')
    print('DONE',len(records),flush=True)

if __name__=='__main__':main()
