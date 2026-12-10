# Modification history:
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Clarify CUDA is a measured benchmark path rather than the default metric backend.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Benchmark exact H0/H1 backends and CUDA with numerical parity checks.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import json,time,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from threadpoolctl import threadpool_limits
import gudhi
from ripser import ripser
from metrics import h0_diagram,legacy_enclosure
from geometry import cylinder_surface


def rips_h0(points):
    tree=gudhi.RipsComplex(points=points).create_simplex_tree(max_dimension=1)
    tree.persistence();d=tree.persistence_intervals_in_dimension(0)
    return np.sort(d[np.isfinite(d[:,1]),1])


def gpu_h0(points):
    import torch
    p=torch.as_tensor(points,dtype=torch.float64,device='cuda')
    m=torch.cdist(p,p,compute_mode='donot_use_mm_for_euclid_dist')
    m.fill_diagonal_(0.)
    matrix=m.cpu().numpy()
    return np.sort(minimum_spanning_tree(coo_matrix(matrix)).data)


def timed(function,*args,repeats=3):
    times=[]
    result=None
    for _ in range(repeats):
        start=time.perf_counter();result=function(*args);times.append(time.perf_counter()-start)
    return result,float(np.median(times))


def seed_work(seed):
    threadpool_limits(1)
    p=cylinder_surface(np.random.default_rng(seed),1024)
    q=np.c_[np.zeros(32),np.zeros(32),np.linspace(-2.4,2.4,32)]
    return float(legacy_enclosure(p,q).sum())+float(h0_diagram(p)[:,1].sum())


def main():
    threadpool_limits(1)
    import torch,scipy,ripser as ripser_package
    gpu=torch.cuda.is_available()
    if gpu:
        gpu_h0(np.random.default_rng(0).normal(size=(32,3))) # context/allocator warm-up
    rows=[]
    for n in [256,512,1024,2048]:
        p=np.random.default_rng(n).normal(size=(n,3))
        expected,tm=timed(lambda p:h0_diagram(p)[:,1],p)
        reference,tg=timed(rips_h0,p)
        np.testing.assert_allclose(expected,reference,rtol=1e-10,atol=1e-11)
        _,tr=timed(lambda p:np.sort(ripser(p,maxdim=0)['dgms'][0][:-1,1]),p)
        row=dict(n=n,mst_cpu_seconds=tm,gudhi_rips_seconds=tg,ripser_h0_seconds=tr,
                 mst_max_error=float(np.max(np.abs(expected-reference))))
        if gpu:
            result,tcu=timed(gpu_h0,p)
            np.testing.assert_allclose(expected,result,rtol=1e-9,atol=1e-10)
            row.update(cuda_distance_plus_cpu_mst_seconds=tcu,cuda_max_error=float(np.max(np.abs(result-expected))))
        rows.append(row)
    # Include spawn overhead in the first parallel wall-clock measurement.
    start=time.perf_counter();serial=[seed_work(i) for i in range(48)];serial_time=time.perf_counter()-start
    start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=4) as pool:parallel=list(pool.map(seed_work,range(48)))
    parallel_time=time.perf_counter()-start
    np.testing.assert_allclose(serial,parallel,rtol=1e-12,atol=1e-12)
    # A larger batch amortizes spawn overhead in the actual 20-seed experiment.
    result=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,gudhi=gudhi.__version__,
        ripser=ripser_package.__version__,torch=torch.__version__,
        gpu=torch.cuda.get_device_name(0) if gpu else None,gpu_memory_bytes=torch.cuda.get_device_properties(0).total_memory if gpu else None,
        rows=rows,parallel_test=dict(tasks=48,workers=4,serial_seconds=serial_time,
            parallel_seconds_including_spawn=parallel_time,speedup=serial_time/parallel_time),
        precision='float64 CPU and CUDA distances; Ripser uses its compiled precision',
        selected='CPU MST H0; Ripser H1; independent trial processes. CUDA is a benchmark-only path, not the default metric backend.')
    Path('data/performance.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
