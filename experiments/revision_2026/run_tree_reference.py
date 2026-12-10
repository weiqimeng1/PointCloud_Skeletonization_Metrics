# Modification history:
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Score public supplied tree branch references with repeated observation subsampling and explicit validity.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import argparse,json,hashlib,io,zipfile,time
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from threadpoolctl import threadpool_limits
from metrics import *
from run_controlled import clean_json

ROOT=Path(__file__).resolve().parent
CONFIG=json.loads((ROOT/'tree_reference_protocol.json').read_text())


def fetch(folder,name):
    import requests
    target=folder/name
    if target.exists():return target
    url='https://www.kaggle.com/api/v1/datasets/download/'+CONFIG['dataset']+'/tree_dataset2%2F'+name
    response=requests.get(url,timeout=90);response.raise_for_status()
    archive=zipfile.ZipFile(io.BytesIO(response.content))
    # Read only the expected NPZ member; do not extract arbitrary archive paths.
    target.write_bytes(archive.read(name))
    return target


def score_file(path):
    threadpool_limits(1)
    data=np.load(path,allow_pickle=False)
    surface=np.asarray(data['xyz'],float);vertices=np.asarray(data['skeleton_xyz'],float)
    counts=np.asarray(data['branch_num_elements'],int)
    assert sum(counts)==len(vertices)
    edges=[];offset=0
    for n in counts:
        edges.extend((offset+i,offset+i+1) for i in range(n-1));offset+=n
    edges=np.asarray(edges,int)
    origin=(surface.max(0)+surface.min(0))/2;scale=1.6/np.ptp(surface,axis=0).max()
    surface=(surface-origin)*scale;vertices=(vertices-origin)*scale
    diagonal=float(np.linalg.norm(np.ptp(surface,axis=0)))
    q,t=sample_graph(vertices,edges,CONFIG['queries'])
    h0_points,_=sample_graph(vertices,edges,CONFIG['h0_reference_sample_count'])
    reference_h0=h0_diagram(h0_points)
    _,regular=smoothness(vertices,edges,CONFIG['regularity_step_diagonal_fraction']*diagonal)
    rows=[]
    for seed in range(CONFIG['seeds']):
        order=np.random.default_rng(seed).permutation(len(surface))
        for n in CONFIG['surface_sample_counts']:
            po=surface[order[:n]]
            beta=summarize_local(legacy_enclosure(po,q))
            center,reasons=cross_section_centeredness(po,q,t,CONFIG['primary_slab_diagonal_fraction']*diagonal)
            thinner,thin_reasons=cross_section_centeredness(po,q,t,CONFIG['sensitivity_slab_diagonal_fraction']*diagonal)
            c=summarize_local(center);thin=summarize_local(thinner)
            db,w1=diagram_distances(h0_diagram(po),reference_h0,original_filter_threshold(po)) if n<=CONFIG['h0_surface_limit'] else (None,None)
            rows.append(dict(file=path.name,seed=seed,surface_points=n,source_points=len(surface),branches=len(counts),
                source_xyz_dtype=str(data['xyz'].dtype),h0_db=db,h0_w1=w1,enclosure=beta['mean'],
                enclosure_fraction=beta['fraction'],centredness=c['mean'],centredness_fraction=c['fraction'],
                valid_fraction=c['valid_fraction'],thin_slab_centredness=thin['mean'],thin_slab_valid_fraction=thin['valid_fraction'],
                regularity=regular,invalid_reasons={r:reasons.count(r) for r in set(reasons)},
                source_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(path.name,'seed',seed,'complete',flush=True)
    return clean_json(rows)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--download-dir',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    args.download_dir.mkdir(parents=True,exist_ok=True)
    paths=[fetch(args.download_dir,name) for name in CONFIG['files']]
    results=[];start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for rows in pool.map(score_file,paths):results.extend(rows)
    (ROOT/'data/tree_reference_raw.json').write_text(json.dumps(results,indent=2,allow_nan=False),encoding='utf8')
    (ROOT/'data/tree_reference_run.json').write_text(json.dumps(dict(cases=len(results),seconds=time.perf_counter()-start,
        dataset=CONFIG['dataset'],files=CONFIG['files'],workers=args.workers),indent=2),encoding='utf8')
    print('DONE',len(results),'reference cases',flush=True)


if __name__=='__main__':main()
