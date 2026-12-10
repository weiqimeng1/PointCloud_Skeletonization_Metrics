# Modification history:
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add reviewer-driven controlled validation, reproducible figures, and performance evaluation.
import numpy as np


def cylinder_surface(rng, count=1024, radius=1., half_length=3.):
    side = int(count*.85)
    theta = rng.uniform(0, 2*np.pi, count)
    z = rng.uniform(-half_length, half_length, count)
    radial = np.full(count, radius)
    radial[side:] *= np.sqrt(rng.uniform(0, 1, count-side))
    z[side:] = rng.choice([-half_length, half_length], count-side)
    return np.c_[radial*np.cos(theta), radial*np.sin(theta), z]


def line_skeleton(count=41):
    vertices = np.c_[np.zeros(count), np.zeros(count), np.linspace(-2.4, 2.4, count)]
    return vertices, np.c_[np.arange(count-1), np.arange(1, count)]


def corrupt(vertices, edges, kind, level, rng):
    v, e = vertices.copy(), edges.copy()
    if kind == 'offset': v[:, 0] += level
    elif kind == 'excursion': v[:, 0] += level*np.exp(-(v[:, 2]/.5)**2)
    elif kind == 'kink': v[:, 0] += level*np.maximum(0, 1-np.abs(v[:, 2])/1.2)
    elif kind == 'jitter': v[:, :2] += rng.normal(0, level, (len(v), 2))
    elif kind == 'gap' and level > 0:
        keep = np.abs(v[:, 2]) >= level/2
        remap = np.cumsum(keep)-1
        good = keep[e].all(axis=1)
        v, e = v[keep], remap[e[good]]
    elif kind == 'edge_cut' and level > 0:
        middle = np.abs(v[e].mean(axis=1)[:, 2])
        e = e[np.argsort(middle)[int(level):]]
    return v, e


def cylinder_mesh(radius=1., half_length=3., count=96):
    t = np.linspace(0, 2*np.pi, count, endpoint=False)
    lower = np.c_[radius*np.cos(t), radius*np.sin(t), np.full(count, -half_length)]
    upper = lower.copy(); upper[:, 2] = half_length
    vertices = np.vstack([lower, upper, [0, 0, -half_length], [0, 0, half_length]])
    faces=[]
    for i in range(count):
        j=(i+1)%count
        faces.extend([[i,j,j+count],[i,j+count,i+count],
                      [2*count,j,i],[2*count+1,i+count,j+count]])
    return vertices, np.asarray(faces)


def winding_number(vertices, faces, queries):
    result=[]
    for q in queries:
        a,b,c=(vertices[faces[:,j]]-q for j in range(3))
        la,lb,lc=(np.linalg.norm(v,axis=1) for v in [a,b,c])
        num=np.einsum('ij,ij->i',a,np.cross(b,c))
        den=la*lb*lc+np.einsum('ij,ij->i',a,b)*lc+np.einsum('ij,ij->i',b,c)*la+np.einsum('ij,ij->i',c,a)*lb
        result.append(np.sum(2*np.arctan2(num,den))/(4*np.pi))
    return np.asarray(result)


def distance_to_segments(points, vertices, edges):
    points=np.atleast_2d(points)
    best=np.full(len(points),np.inf)
    for a,b in edges:
        start=vertices[a]; vector=vertices[b]-start
        t=np.clip((points-start)@vector/np.dot(vector,vector),0,1)
        best=np.minimum(best,np.linalg.norm(points-start-t[:,None]*vector,axis=1))
    return best


def navigation_scene(kind):
    if kind=='straight':
        v=np.array([[-3.,0,0],[3.,0,0]])
    elif kind=='bend':
        t=np.linspace(-np.pi/2,0,13)
        v=np.c_[3*np.cos(t),3*np.sin(t),np.zeros(len(t))]
    elif kind=='fork':
        v=np.array([[-3.,0,0],[0,0,0],[3,2,0],[3,-2,0]])
        return v,np.array([[0,1],[1,2],[1,3]])
    elif kind=='loop':
        t=np.linspace(0,2*np.pi,24,endpoint=False)
        v=np.c_[3*np.cos(t),3*np.sin(t),np.zeros(len(t))]
        return v,np.c_[np.arange(len(v)),np.roll(np.arange(len(v)),-1)]
    else: raise ValueError(kind)
    return v,np.c_[np.arange(len(v)-1),np.arange(1,len(v))]


def capsule_surface(rng, vertices, edges, count=1200, radius=.65):
    """Samples the boundary of a union of segment capsules, with outward normals."""
    edge_lengths=np.linalg.norm(vertices[edges[:,1]]-vertices[edges[:,0]],axis=1)
    weights=2*np.pi*radius*edge_lengths+4*np.pi*radius**2
    points, normals=[],[]
    while sum(map(len,points)) < count:
        n=max(200,count)
        indices=rng.choice(len(edges),n,p=weights/weights.sum())
        samples=np.empty((n,3)); ns=np.empty((n,3))
        for edge_index in np.unique(indices):
            mask=np.flatnonzero(indices==edge_index); k=len(mask)
            a,b=vertices[edges[edge_index]]; direction=(b-a)/edge_lengths[edge_index]
            u=np.eye(3)[np.argmin(np.abs(direction))]; u=np.cross(direction,u);u/=np.linalg.norm(u)
            w=np.cross(direction,u)
            theta=rng.uniform(0,2*np.pi,k)
            side=rng.random(k) < edge_lengths[edge_index]/(edge_lengths[edge_index]+2*radius)
            local=np.c_[np.cos(theta),np.sin(theta)]
            normals0=local[:,0,None]*u+local[:,1,None]*w
            axial=rng.uniform(0,1,k)
            # Hemisphere surface measure is uniform in axial normal coordinate.
            sign=rng.choice([-1,1],k); mu=rng.uniform(0,1,k)
            capnormal=np.sqrt(1-mu**2)[:,None]*normals0+(sign*mu)[:,None]*direction
            normals0[~side]=capnormal[~side]
            axial[~side]=(sign[~side]>0).astype(float)
            ns[mask]=normals0
            samples[mask]=a+axial[:,None]*(b-a)+radius*normals0
        # Reject capsule surface covered by another capsule.
        keep=distance_to_segments(samples,vertices,edges)>=radius-1e-7
        points.append(samples[keep]);normals.append(ns[keep])
    return np.vstack(points)[:count],np.vstack(normals)[:count]


def write_ply(path,points,normals):
    with open(path,'w',encoding='ascii') as f:
        f.write('ply\nformat ascii 1.0\nelement vertex %d\n'%len(points))
        for name in ['x','y','z','nx','ny','nz']:f.write('property float '+name+'\n')
        f.write('end_header\n')
        np.savetxt(f,np.c_[points,normals],fmt='%.9g')
