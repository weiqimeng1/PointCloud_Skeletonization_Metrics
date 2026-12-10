# Modification history:
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Validate skeleton-guided Fourier slices and opposing two-finger contact candidates with an independent analytic surface oracle.
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import argparse,json,time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits
from metrics import cross_section_centeredness

ROOT=Path(__file__).resolve().parent


def radial(shape,t):
    if shape=='circular_cylinder':return np.ones_like(t)
    if shape=='elliptic_cylinder':return 1.25*.75/np.sqrt((.75*np.cos(t))**2+(1.25*np.sin(t))**2)
    return 1+.18*np.cos(3*t)+.1*np.sin(2*t)


def boundary(shape,t):
    r=radial(shape,t)
    return np.column_stack([r*np.cos(t),r*np.sin(t)])


def boundary_derivative(shape,t):
    r=radial(shape,t)
    if shape=='circular_cylinder':dr=np.zeros_like(t)
    elif shape=='elliptic_cylinder':
        denominator=(.75*np.cos(t))**2+(1.25*np.sin(t))**2
        dr=-1.25*.75*(1.25**2-.75**2)*np.sin(t)*np.cos(t)/denominator**1.5
    else:dr=-.54*np.sin(3*t)+.2*np.cos(2*t)
    return np.column_stack([dr*np.cos(t)-r*np.sin(t),dr*np.sin(t)+r*np.cos(t)])


def sample_surface(shape,seed,count=8192):
    rng=np.random.default_rng(seed);theta=rng.uniform(0,2*np.pi,count)
    points=np.column_stack([boundary(shape,theta),rng.uniform(-3,3,count)])
    cap=np.arange(int(.9*count),count)
    points[cap,:2]*=np.sqrt(rng.uniform(0,1,len(cap)))[:,None]
    points[cap,2]=rng.choice([-3.,3.],len(cap))
    return points


def frame(tilt,azimuth):
    # u is the projected offset/tilt direction; v is transverse. This removes
    # arbitrary frame flips when a small tilt changes the selected world axis.
    a=np.deg2rad(tilt);d=np.array([np.cos(azimuth),np.sin(azimuth),0.])
    tangent=np.sin(a)*d+np.cos(a)*np.array([0.,0.,1.])
    u=np.cos(a)*d-np.sin(a)*np.array([0.,0.,1.]);v=np.cross(tangent,u)
    return np.column_stack([u,v]),tangent


def design(theta,degree=4):
    return np.column_stack([np.ones_like(theta)]+[f(k*theta) for k in range(1,degree+1) for f in [np.cos,np.sin]])


def fit_slice(points,q,tangent,basis):
    mask=np.abs((points-q)@tangent)<=.2
    xy=(points[mask]-q)@basis;theta=np.arctan2(xy[:,1],xy[:,0]);r=np.linalg.norm(xy,axis=1)
    if len(xy)<80:return None,xy,'insufficient_points'
    gaps=np.diff(np.r_[np.sort(theta),np.sort(theta)[0]+2*np.pi])
    if np.max(gaps)>np.deg2rad(35):return None,xy,'angular_support'
    matrix=design(theta)
    if np.linalg.cond(matrix)>1e6:return None,xy,'ill_conditioned'
    coeff=np.linalg.lstsq(matrix,r,rcond=None)[0]
    if np.min(design(np.linspace(-np.pi,np.pi,720,endpoint=False))@coeff)<=0:return None,xy,'nonpositive_radius'
    return coeff,xy,'valid'


def estimate_normals(points,tree,contacts,origin,tangent):
    _,indices=tree.query(contacts,k=32);near=points[indices]
    centered=near-near.mean(axis=1,keepdims=True)
    _,vectors=np.linalg.eigh(np.einsum('nki,nkj->nij',centered,centered))
    normals=vectors[:,:,0]
    orient=contacts-origin
    orient-=((orient@tangent)[:,None]*tangent)
    normals*=np.where(np.einsum('ij,ij->i',normals,orient)<0,-1.,1.)[:,None]
    return normals


def true_contacts(shape,contacts):
    # Global nearest side point on a dense parametric polyline. This oracle
    # does not use the fitted slice model. Segment projection bounds the error
    # to the 4096-segment boundary discretization, tested analytically below.
    t=np.linspace(0,2*np.pi,4096,endpoint=False);b=boundary(shape,t)
    index=cKDTree(b).query(contacts[:,:2])[1]
    candidates=[];distances=[]
    for shift in [-1,0]:
        a=b[(index+shift)%len(b)];end=b[(index+shift+1)%len(b)];vector=end-a
        f=np.clip(np.einsum('ij,ij->i',contacts[:,:2]-a,vector)/np.einsum('ij,ij->i',vector,vector),0,1)
        nearest=a+f[:,None]*vector
        candidates.append(nearest);distances.append(np.linalg.norm(nearest-contacts[:,:2],axis=1))
    select=distances[1]<distances[0];xy=np.where(select[:,None],candidates[1],candidates[0])
    angle=np.arctan2(xy[:,1],xy[:,0])
    derivative=boundary_derivative(shape,angle)
    normal=np.column_stack([derivative[:,1],-derivative[:,0],np.zeros(len(xy))])
    normal/=np.linalg.norm(normal,axis=1)[:,None]
    true=np.column_stack([xy,contacts[:,2]])
    return true,normal,np.minimum(*distances)


def geometry_checks():
    theta=np.linspace(0,2*np.pi,100,endpoint=False)
    for shape in ['circular_cylinder','elliptic_cylinder','asymmetric_extrusion']:
        numerical=(boundary(shape,theta+1e-5)-boundary(shape,theta-1e-5))/(2e-5)
        np.testing.assert_allclose(boundary_derivative(shape,theta),numerical,atol=1e-8)
    c=np.column_stack([np.cos(theta),np.sin(theta),np.zeros(100)])
    _,normals,error=true_contacts('circular_cylinder',c)
    assert np.max(error)<1e-6 and np.max(np.linalg.norm(normals-c,axis=1))<1e-5
    b,t=frame(0,0);coeff,_,reason=fit_slice(sample_surface('circular_cylinder',0),np.zeros(3),t,b)
    assert reason=='valid' and np.max(abs(design(theta)@coeff-1))<1e-10
    # Parallel tangent planes alone do not imply compatibility with the chord:
    # two planes with normals perpendicular to the closing line fail the cone.
    chord=np.array([1.,0,0]);n=np.array([0.,1.,0])
    assert abs(n@(-n))==1 and abs(n@chord)<1/np.sqrt(1+.5**2)


def run_case(task):
    threadpool_limits(1);shape,seed=task
    points=sample_surface(shape,seed);tree=cKDTree(points)
    azimuth=np.random.default_rng(seed+9871).uniform(0,2*np.pi)
    angles=np.arange(24)*np.pi/24;rows=[];queries=[]
    conditions=[('reference',0.,0.)]+[('offset',x,0.) for x in [.25,.5,.75]]+[('tilt',0.,x) for x in [15.,30.,45.]]
    for condition,offset,tilt in conditions:
        basis,tangent=frame(tilt,azimuth)
        record=[];failures={}
        for z in [-1.5,0.,1.5]:
            q=np.array([offset*np.cos(azimuth),offset*np.sin(azimuth),z])
            coeff,xy,reason=fit_slice(points,q,tangent,basis)
            if coeff is None:
                failures[reason]=failures.get(reason,0)+1
                for angle in angles:record.append(dict(valid=False,angle=float(angle),z=z))
                continue
            a=np.r_[angles,angles+np.pi];r=design(a)@coeff
            xy_contact=np.column_stack([r*np.cos(a),r*np.sin(a)])
            contact=q+xy_contact@basis.T
            estimated=estimate_normals(points,tree,contact,q,tangent)
            true,true_normal,residual=true_contacts(shape,contact)
            for i,angle in enumerate(angles):
                plus,minus=contact[i],contact[i+24]
                chord=(plus-minus)/np.linalg.norm(plus-minus)
                chord_true=true[i]-true[i+24];width_true=np.linalg.norm(chord_true);chord_true/=width_true
                # Outward normal at minus should align with -chord; at plus
                # with +chord. The corresponding inward forces oppose them.
                est_cos=min(estimated[i]@chord,-estimated[i+24]@chord)
                true_cos=min(true_normal[i]@chord,-true_normal[i+24]@chord)
                parallel=np.rad2deg(np.arccos(np.clip(-estimated[i]@estimated[i+24],-1,1)))
                primary_positions=max(residual[i],residual[i+24])<=.05 and max(abs(plus[2]),abs(minus[2]))<2.8
                width=float(np.linalg.norm(plus-minus))
                outcomes={}
                for mu in [.25,.5,.75]:
                    for opening in [2.,2.5,3.]:
                        outcomes[f'{mu:g}_{opening:g}']=bool(primary_positions and max(width,width_true)<=opening and true_cos>=1/np.sqrt(1+mu**2))
                predicted=bool(width<=2.5 and est_cos>=1/np.sqrt(1+.5**2))
                record.append(dict(valid=True,angle=float(angle),z=z,width=width,surface_residual=float(max(residual[i],residual[i+24])),
                    estimated_cone_cos=float(est_cos),true_cone_cos=float(true_cos),plane_angle_degrees=float(parallel),
                    predicted=predicted,accepted=outcomes['0.5_2.5'],outcomes=outcomes,
                    contact_plus=plus.tolist(),contact_minus=minus.tolist()))
        origins=np.array([[offset*np.cos(azimuth),offset*np.sin(azimuth),z] for z in [-1.5,0.,1.5]])
        centre_values,_=cross_section_centeredness(points,origins,np.tile(tangent,(3,1)),.4)
        centre_valid=np.isfinite(centre_values)
        n=len(record);valid=[r for r in record if r['valid']];predicted=[r for r in valid if r['predicted']]
        accepted=sum(r.get('accepted',False) for r in record)
        row=dict(shape=shape,seed=seed,condition=condition,offset=offset,tilt=tilt,queries=n,fit_valid_fraction=len(valid)/n,
            candidate_fraction=accepted/n,predicted_fraction=len(predicted)/n,
            verified_precision=sum(r['accepted'] for r in predicted)/len(predicted) if predicted else None,
            mean_surface_residual=float(np.mean([r['surface_residual'] for r in valid])) if valid else None,
            mean_plane_angle_degrees=float(np.mean([r['plane_angle_degrees'] for r in valid])) if valid else None,
            ellipse_centredness=float(np.mean(centre_values[centre_valid])) if centre_valid.any() else None,
            ellipse_centredness_valid_fraction=float(np.mean(centre_valid)),
            fit_failure_reasons=failures,sensitivity={key:sum(r.get('outcomes',{}).get(key,False) for r in record)/n for key in [f'{mu:g}_{w:g}' for mu in [.25,.5,.75] for w in [2.,2.5,3.]]})
        rows.append(row)
        queries.append(dict(shape=shape,seed=seed,condition=condition,offset=offset,tilt=tilt,records=record))
    return rows,queries


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    geometry_checks();start=time.perf_counter();rows=[];queries=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for r,q in pool.map(run_case,[(s,k) for s in ['circular_cylinder','elliptic_cylinder','asymmetric_extrusion'] for k in range(20)]):rows.extend(r);queries.extend(q)
    for name,value in [('grasp_geometry_raw',rows),('grasp_geometry_queries',queries),('grasp_geometry_run',dict(cases=len(rows),contact_queries=sum(r['queries'] for r in rows),workers=args.workers,seconds=time.perf_counter()-start,checks_passed=True))]:
        (ROOT/'data'/f'{name}.json').write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf8')
    print('Completed',len(rows),'paired geometric grasp cases;',sum(r['queries'] for r in rows),'contact queries.')


if __name__=='__main__':main()
