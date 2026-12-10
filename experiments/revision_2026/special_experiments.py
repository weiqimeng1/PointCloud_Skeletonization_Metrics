# Modification history:
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add H1, resampling, projection rotation and winding-reference controls.
import json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from ripser import ripser
import gudhi
from metrics import *
from geometry import *


def main():
    data={}
    # The same piecewise linear curve, subdivided without changing its geometry.
    subdivision=[]
    for count in [1,2,4,8,16,32]:
        p=np.vstack([np.c_[np.linspace(0,1,count+1),np.zeros(count+1),np.zeros(count+1)],
                     np.c_[np.ones(count),np.linspace(0,1,count+1)[1:],np.zeros(count)]])
        e=np.c_[np.arange(len(p)-1),np.arange(1,len(p))]
        old,new=smoothness(p,e,.15)
        subdivision.append(dict(subdivisions=count,legacy=old,revised=new))
    data['subdivision']=subdivision
    # Circular points: distinguish a true arc deletion from mere resampling.
    t=np.linspace(0,2*np.pi,96,endpoint=False)
    circle=np.c_[np.cos(t),np.sin(t),np.zeros(len(t))]
    base=ripser(circle,maxdim=1)['dgms']
    rows=[]
    for gap in [0,15,30,60,90,120]:
        p=circle[t>=np.deg2rad(gap)]
        d=ripser(p,maxdim=1)['dgms']
        rows.append(dict(kind='arc_gap',level=gap,points=len(p),
            h0=diagram_distances(base[0],d[0])[0],h1=diagram_distances(base[1],d[1])[0]))
    for count in [24,32,48,64,96]:
        angle=np.linspace(0,2*np.pi,count,endpoint=False)
        p=np.c_[np.cos(angle),np.sin(angle),np.zeros(count)]
        d=ripser(p,maxdim=1)['dgms']
        rows.append(dict(kind='resampling',level=count,points=count,
            h0=diagram_distances(base[0],d[0])[0],h1=diagram_distances(base[1],d[1])[0]))
    data['loop']=rows
    tree=gudhi.RipsComplex(points=circle[:48]).create_simplex_tree(max_dimension=2)
    tree.persistence()
    rip=ripser(circle[:48],maxdim=1)['dgms'][1]
    data['ripser_gudhi_h1_parity_bottleneck']=float(gudhi.bottleneck_distance(tree.persistence_intervals_in_dimension(1),rip))
    surface=cylinder_surface(np.random.default_rng(100),1024)
    mesh,faces=cylinder_mesh()
    queries=np.array([[0,0,0],[.8,0,0],[1.2,0,0],[2,0,0],[0,0,3.5]])
    rotations=[]
    for seed in range(20):
        rotation=Rotation.random(random_state=seed).as_matrix()
        rotated=surface@rotation.T; q=queries@rotation.T
        scale=1.6/6 # fixed scale, no orientation-dependent bounding-box renormalization
        beta=legacy_enclosure(rotated*scale,q*scale)
        winding=winding_number(mesh@rotation.T,faces,q)
        for i in range(len(queries)):
            rotations.append(dict(seed=seed,query=i,legacy_enclosure=float(beta[i]),
                winding=float(winding[i]),analytic_inside=bool(i<2)))
    data['rotation']=rotations
    data['turns']=[dict(turn_degrees=float(a),legacy=float(abs(1-2*a/180)),revised=float(1-a/180)) for a in np.linspace(0,180,181)]
    Path('data/special.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    print('special controls complete; H1 parity:',data['ripser_gudhi_h1_parity_bottleneck'])

if __name__=='__main__':main()
