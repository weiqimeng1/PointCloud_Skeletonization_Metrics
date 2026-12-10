# Modification history:
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Reevaluate saved native L1 outputs with subdivision-invariant edge attachment.
import json
from pathlib import Path
import numpy as np
from run_navigation import ROOT,graph_path,oracle_grid,check_path,choose


def clean(value):
    if isinstance(value,dict):return {k:clean(v) for k,v in value.items()}
    if isinstance(value,list):return [clean(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def main():
    # Analytic straight-line check catches nearest-vertex detours and failures.
    v=np.array([[0.,0,0],[10,0,0]]);e=np.array([[0,1]])
    path=graph_path(v,e,np.array([3.,0,0]),np.array([7.,0,0]))
    assert np.isclose(np.linalg.norm(np.diff(path,axis=0),axis=1).sum(),4.)
    results=[]
    for folder in sorted((ROOT/'data/navigation').iterdir()):
        if not (folder/'results.json').exists():continue
        geometry=np.load(folder/'geometry.npz')
        truth,edges,queries=[geometry[k] for k in ['truth','truth_edges','queries']]
        oracle=oracle_grid(truth,edges)
        reference=[check_path(graph_path(truth,edges,s,g),oracle) for s,g in queries]
        for row in json.loads((folder/'results.json').read_text()):
            graph_file=folder/f'radius_{row["radius"]:g}'/'graph.npz'
            row['reference_tasks']=reference
            if graph_file.exists():
                graph=np.load(graph_file)
                tasks=[check_path(graph_path(graph['vertices'],graph['edges'],s,g),oracle) for s,g in queries]
                row.update(tasks=tasks,success_rate=float(np.mean([x['success'] for x in tasks])),
                           reachable_rate=float(np.mean([x['reachable'] for x in tasks])))
            row['evaluation_version']='edge_projection_v2'
            results.append(row)
    selections=[]
    for scene,seed in sorted({(x['scene'],x['seed']) for x in results}):
        candidates=[x for x in results if x['scene']==scene and x['seed']==seed]
        for method in ['default','shortest_graph','enclosure','centredness','smoothness','diagnostic_vector']:
            selected=choose(candidates,method)
            selections.append(dict(scene=scene,seed=seed,split='test' if scene in ['fork','loop'] else 'development',
                method=method,selected_radius=selected['radius'],success_rate=selected['success_rate'],
                reachable_rate=selected['reachable_rate'],extraction_failed=selected['extraction_failed']))
    for name,data in [('navigation_raw',results),('navigation_selections',selections)]:
        (ROOT/f'data/{name}.json').write_text(json.dumps(clean(data),indent=2,allow_nan=False),encoding='utf-8')
    print('Reevaluated',len(results),'candidates; endpoint projection analytic check passed.')


if __name__=='__main__':main()
