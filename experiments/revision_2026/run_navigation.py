# Modification history:
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Add separate observation-stress runs with a fixed clean normalization and independent truth oracle.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add genuine L1-medial batch candidates and independent voxel navigation evaluation.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Project task endpoints onto graph edges to remove vertex-density attachment bias.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse,json,time,subprocess,heapq,csv,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt,map_coordinates
from threadpoolctl import threadpool_limits
from geometry import *
from metrics import *

ROOT=Path(__file__).resolve().parent
EXE=ROOT/'l1_runtime/PointCloudL1.exe'
RADIUS=.65
GRID_STEP=RADIUS/8
ROBOT_RADIUS=.2
RADII=[.05,.075,.1]


def read_skel(path):
    lines=path.read_text().splitlines()
    branches=[];samples=[]
    for i,line in enumerate(lines):
        if line.startswith('CNN '):
            count=int(line.split()[1]);branches.append(np.array([[float(x) for x in s.split()[:3]] for s in lines[i+1:i+1+count]]))
        elif line.startswith('SN '):
            count=int(line.split()[1]);samples=np.array([[float(x) for x in s.split()[:3]] for s in lines[i+1:i+1+count]])
    return branches,np.asarray(samples)


def graph_from_branches(branches,tolerance):
    allv=[];alle=[]
    for branch in branches:
        offset=len(allv);allv.extend(branch)
        alle.extend([(offset+i,offset+i+1) for i in range(len(branch)-1)])
    if not allv:return np.empty((0,3)),np.empty((0,2),int)
    vertices=np.asarray(allv);parents=np.arange(len(vertices))
    def find(a):
        while parents[a]!=a:parents[a]=parents[parents[a]];a=parents[a]
        return a
    for a,b in cKDTree(vertices).query_pairs(tolerance):parents[find(a)]=find(b)
    roots=np.array([find(i) for i in range(len(vertices))])
    unique=np.unique(roots);remap={k:i for i,k in enumerate(unique)}
    merged=np.array([vertices[roots==k].mean(axis=0) for k in unique])
    e=np.array([(remap[roots[a]],remap[roots[b]]) for a,b in alle if roots[a]!=roots[b]],int).reshape(-1,2)
    if len(e):e=np.unique(np.sort(e,axis=1),axis=0)
    return merged,e


def graph_path(vertices,edges,start,goal,attach_limit=2*RADIUS):
    if not len(edges):return None
    # Virtual vertices at closest edge projections make attachment invariant to
    # insertion of collinear vertices, including the two-vertex reference line.
    origins=vertices[edges[:,0]];directions=vertices[edges[:,1]]-origins
    squared=np.einsum('ij,ij->i',directions,directions)
    projections=[];chosen=[]
    for point in [start,goal]:
        t=np.clip(np.divide(np.einsum('ij,ij->i',point-origins,directions),
                            squared,out=np.zeros_like(squared),where=squared>0),0,1)
        projected=origins+t[:,None]*directions
        index=np.argmin(np.linalg.norm(projected-point,axis=1))
        if np.linalg.norm(projected[index]-point)>attach_limit:return None
        chosen.append(index);projections.append(projected[index])
    a,b=len(vertices),len(vertices)+1
    vertices=np.vstack([vertices,projections])
    neighbors=[[] for _ in vertices]
    for i,j in edges:
        d=np.linalg.norm(vertices[i]-vertices[j]);neighbors[i].append((j,d));neighbors[j].append((i,d))
    for virtual,index in zip([a,b],chosen):
        for endpoint in edges[index]:
            d=np.linalg.norm(vertices[virtual]-vertices[endpoint])
            neighbors[virtual].append((endpoint,d));neighbors[endpoint].append((virtual,d))
    if chosen[0]==chosen[1]:
        d=np.linalg.norm(vertices[a]-vertices[b]);neighbors[a].append((b,d));neighbors[b].append((a,d))
    heap=[(0.,a)];cost={a:0.};parent={}
    while heap:
        d,u=heapq.heappop(heap)
        if u==b:break
        if d>cost[u]:continue
        for v,w in neighbors[u]:
            candidate=d+w
            if candidate<cost.get(v,np.inf):cost[v]=candidate;parent[v]=u;heapq.heappush(heap,(candidate,v))
    if b not in cost:return None
    chain=[b]
    while chain[-1]!=a:chain.append(parent[chain[-1]])
    return np.vstack([start,vertices[chain[::-1]],goal])


def oracle_grid(vertices,edges,step=GRID_STEP):
    lo=vertices.min(axis=0)-RADIUS-3*step;hi=vertices.max(axis=0)+RADIUS+3*step
    axes=[np.arange(a,b+step/2,step) for a,b in zip(lo,hi)]
    mesh=np.meshgrid(*axes,indexing='ij')
    points=np.column_stack([x.ravel() for x in mesh])
    inside=(distance_to_segments(points,vertices,edges)<=RADIUS).reshape(mesh[0].shape)
    # Conservative offset for voxel discretization; still a discrete-world experiment.
    clearance=distance_transform_edt(inside)*step-np.sqrt(3)*step/2
    return lo,step,clearance


def check_path(path,oracle):
    if path is None:return dict(reachable=False,success=False,length=None,min_clearance=None)
    lo,step,clearance=oracle
    parts=[]
    for a,b in zip(path[:-1],path[1:]):
        n=max(2,int(np.ceil(np.linalg.norm(b-a)/(step/4)))+1)
        parts.append(np.linspace(a,b,n))
    points=np.vstack(parts)
    margin=map_coordinates(clearance,((points-lo)/step).T,order=1,mode='constant',cval=-step)
    return dict(reachable=True,success=bool(margin.min()>=ROBOT_RADIUS),
        length=float(np.linalg.norm(np.diff(path,axis=0),axis=1).sum()),min_clearance=float(margin.min()))


def queries_for_scene(vertices,edges,seed,count=12):
    rng=np.random.default_rng(90000+seed)
    query=[]
    for _ in range(count):
        while True:
            chosen=rng.choice(len(edges),2)
            uv=rng.uniform(.05,.95,2)
            pts=np.array([vertices[edges[e,0]]+u*(vertices[edges[e,1]]-vertices[edges[e,0]]) for e,u in zip(chosen,uv)])
            if np.linalg.norm(pts[0]-pts[1])>1.5:break
        query.append(pts)
    return np.asarray(query)


def run_environment(scene,seed,condition='clean'):
    threadpool_limits(1)
    rng=np.random.default_rng(50000+seed)
    truth,truth_edges=navigation_scene(scene)
    # Paired geometry variation, fixed before all candidates and queries.
    truth=truth*np.array([rng.uniform(.9,1.1),rng.uniform(.9,1.1),1.])
    surface,normals=capsule_surface(rng,truth,truth_edges,1200,RADIUS)
    center=(surface.max(axis=0)+surface.min(axis=0))/2
    scale=1.6/np.ptp(surface,axis=0).max()
    observation_rng=np.random.default_rng(70000+seed)
    if condition=='gaussian_noise_0.05R':
        surface=surface+observation_rng.normal(0,.05*RADIUS,surface.shape)
    elif condition=='sparse_500':
        indices=observation_rng.choice(len(surface),500,replace=False)
        surface,normals=surface[indices],normals[indices]
    elif condition=='partial_view_angular_sector':
        # All scene centrelines lie in z=0: retain one normal hemisphere.
        # This is a controlled half-cross-section proxy, not ray-cast occlusion.
        keep=normals[:,2]<=0
        surface,normals=surface[keep],normals[keep]
    elif condition!='clean':raise ValueError(condition)
    normalized=(surface-center)*scale
    initial=rng.choice(len(surface),min(500,len(surface)),replace=False)
    parent=ROOT/'data/navigation' if condition=='clean' else ROOT/'data/navigation_stress'/condition
    folder=parent/f'{scene}_{seed:02}'
    folder.mkdir(parents=True,exist_ok=True)
    original=folder/'original.ply';samples=folder/'samples.ply'
    write_ply(original,normalized,normals);write_ply(samples,normalized[initial],normals[initial])
    oracle=oracle_grid(truth,truth_edges)
    queries=queries_for_scene(truth,truth_edges,seed)
    np.savez_compressed(folder/'geometry.npz',surface=surface,normals=normals,truth=truth,truth_edges=truth_edges,queries=queries,center=center,scale=scale)
    reference_results=[check_path(graph_path(truth,truth_edges,s,g),oracle) for s,g in queries]
    surface_h0=h0_diagram(normalized)
    threshold=original_filter_threshold(normalized)
    candidates=[]
    for radius in RADII:
        run=folder/f'radius_{radius:g}';run.mkdir(exist_ok=True)
        command=[str(EXE),'--batch','--self-test',str(run),'--iterations','500',
            '--input-original',str(original),'--input-samples',str(samples),'--radius',str(radius),'--seed',str(seed)]
        start=time.perf_counter()
        row=dict(scene=scene,seed=seed,radius=radius,condition=condition,algorithm='L1-medial original algorithm / Qt6 compatibility port',
            surface_points=len(surface),initial_samples=len(initial))
        try:
            info=subprocess.STARTUPINFO();info.dwFlags|=subprocess.STARTF_USESHOWWINDOW;info.wShowWindow=0
            with (run/'stdout.log').open('w') as out,(run/'stderr.log').open('w') as err:
                process=subprocess.run(command,stdout=out,stderr=err,startupinfo=info,timeout=120)
            report=json.loads((run/'report.json').read_text())
            if process.returncode!=0 or not report['passed']:raise RuntimeError('batch runner failed')
            branches,pointset=read_skel(run/'iteration-result.skel')
            v,e=graph_from_branches(branches,.08*RADIUS*scale)
            phys_v=v/scale+center
            task=[check_path(graph_path(phys_v,e,s,g),oracle) for s,g in queries]
            q,t=sample_graph(v,e,32)
            beta=legacy_enclosure(normalized,q)
            c,reasons=cross_section_centeredness(normalized,q,t,.02*np.linalg.norm(np.ptp(normalized,axis=0)))
            bsummary,csummary=summarize_local(beta),summarize_local(c)
            legacy,regular=smoothness(v,e,.15*RADIUS*scale)
            db,_=diagram_distances(surface_h0,h0_diagram(pointset),threshold)
            row.update(extraction_failed=not len(e),algorithm_stopped=report['algorithm_stopped'],
                iterations=report['iterations'],branches=len(branches),vertices=len(v),edges=len(e),
                graph_components=components(v,e),enclosure=bsummary['mean'],
                enclosure_fraction=bsummary['fraction'],centredness=csummary['mean'],
                centredness_fraction=csummary['fraction'],valid_fraction=csummary['valid_fraction'],
                smoothness=regular,smoothness_legacy=legacy,h0_db=db,
                graph_length=float(np.linalg.norm(phys_v[e[:,1]]-phys_v[e[:,0]],axis=1).sum()) if len(e) else 0.,
                tasks=task,reference_tasks=reference_results,
                reachable_rate=float(np.mean([x['reachable'] for x in task])),success_rate=float(np.mean([x['success'] for x in task])),
                elapsed_seconds=time.perf_counter()-start)
            np.savez_compressed(run/'graph.npz',vertices=phys_v,edges=e,beta=beta,centeredness=c,queries=q/scale+center)
        except Exception as error:
            row.update(extraction_failed=True,error=str(error),success_rate=0.,reachable_rate=0.,elapsed_seconds=time.perf_counter()-start)
        candidates.append(row)
    (folder/'results.json').write_text(json.dumps(candidates,indent=2,allow_nan=True),encoding='utf-8')
    return candidates


def choose(candidates,method):
    usable=[x for x in candidates if not x['extraction_failed']]
    if method=='default':return next(x for x in candidates if x['radius']==.075)
    if not usable:return candidates[0]
    def val(x,key):
        value=x.get(key,np.nan)
        return value if value is not None and np.isfinite(value) else -np.inf
    if method=='shortest_graph':return min(usable,key=lambda x:x['graph_length'])
    if method=='enclosure':return max(usable,key=lambda x:val(x,'enclosure'))
    if method=='centredness':return max(usable,key=lambda x:val(x,'centredness')*val(x,'valid_fraction'))
    if method=='smoothness':return max(usable,key=lambda x:val(x,'smoothness'))
    if method=='diagnostic_vector':
        return max(usable,key=lambda x:(val(x,'enclosure_fraction')>=.75,
            val(x,'valid_fraction')>=.5,val(x,'centredness'),val(x,'smoothness')))
    raise ValueError(method)


def main():
    p=argparse.ArgumentParser();p.add_argument('--seeds',type=int,default=5);p.add_argument('--workers',type=int,default=4)
    p.add_argument('--scenes',nargs='+',default=['straight','bend','fork','loop']);a=p.parse_args()
    config=dict(seeds=list(range(a.seeds)),scenes=a.scenes,radii=RADII,grid_step=GRID_STEP,
        sphere_robot_radius=ROBOT_RADIUS,path_sampling_step=GRID_STEP/4,endpoint_attachment_limit=2*RADIUS,
        graph_merge_tolerance=.08*RADIUS,development_families=['straight','bend'],held_out_families=['fork','loop'],
        rule='lexicographic enclosure_fraction>=.75, valid_fraction>=.5, conditional_centredness, fixed-scale_smoothness',
        reference='Known centreline graph, not a shortest voxel path',
        limitations='Discrete voxel clearance oracle; no controller/dynamics; L1 only until native MATLAB available',
        l1_exe_sha256=hashlib.sha256(EXE.read_bytes()).hexdigest())
    (ROOT/'data/navigation_protocol.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    results=[];start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run_environment,scene,seed):(scene,seed) for scene in a.scenes for seed in range(a.seeds)}
        for future in as_completed(futures):
            result=future.result();results.extend(result)
            print(f'{futures[future]}: {[x.get("branches",0) for x in result]} branches; {time.perf_counter()-start:.1f}s',flush=True)
    (ROOT/'data/navigation_raw.json').write_text(json.dumps(results,indent=2,allow_nan=True),encoding='utf-8')
    selections=[]
    for scene in a.scenes:
        for seed in range(a.seeds):
            candidates=[x for x in results if x['scene']==scene and x['seed']==seed]
            for method in ['default','shortest_graph','enclosure','centredness','smoothness','diagnostic_vector']:
                selected=choose(candidates,method)
                selections.append(dict(scene=scene,seed=seed,split='test' if scene in ['fork','loop'] else 'development',
                    method=method,selected_radius=selected['radius'],success_rate=selected['success_rate'],
                    reachable_rate=selected['reachable_rate'],extraction_failed=selected['extraction_failed']))
    (ROOT/'data/navigation_selections.json').write_text(json.dumps(selections,indent=2),encoding='utf-8')
    print('DONE',len(results),'genuine algorithm candidates',flush=True)

if __name__=='__main__':main()
