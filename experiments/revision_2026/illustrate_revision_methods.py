# Modification history:
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Restore shape intuition in H0 controls and clarify query geometry, finite slabs and fitted centers with reproducible vector diagrams.
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy.spatial import Delaunay,ConvexHull
from geometry import cylinder_surface
from metrics import h0_diagram,diagram_distances,fit_ellipse
from run_grasp_geometry import sample_surface

ROOT=Path(__file__).resolve().parent;FIG=ROOT/'figures'
BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73';GRAY='#777777'
plt.rcParams.update({'font.size':10,'axes.titlesize':10,'axes.labelsize':9,'pdf.fonttype':42,'legend.fontsize':8})


def save(fig,name):
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight');fig.savefig(FIG/(name+'.png'),bbox_inches='tight',dpi=250);plt.close(fig)


def h0_controls():
    x=np.linspace(-1,1,21);axis=np.column_stack([x,np.zeros(21),np.zeros(21)])
    boundary=np.vstack([np.column_stack([x,np.full(21,y),np.zeros(21)]) for y in [-.25,.25]])
    boundary=np.vstack([boundary,[[xx,yy,0] for xx in [-1,1] for yy in [-.125,0,.125]]])
    cases=[('Boundary to axis',boundary,axis,'Geometry and sampling both change'),
        ('Identity',axis,axis,'Same coordinates'),('Rigid translation',axis,axis+[0,.25,0],'Distances unchanged'),
        ('Thinning',axis,axis[::2],'21 to 11 points; same endpoints'),
        ('Geometric gap',axis,axis[np.abs(x)>.21],'Remove middle coordinates'),
        ('Edge-only cut',axis,axis,'Same coordinates; one edge removed')]
    fig,axes=plt.subplots(6,2,figsize=(6.5,7.4),layout='constrained',gridspec_kw={'width_ratios':[1.1,1.]});records=[]
    for i,(name,a,b,note) in enumerate(cases):
        ax,bars=axes[i]
        ax.scatter(a[:,0],a[:,1],s=14,facecolors='none',edgecolors=BLUE,lw=.8,zorder=3)
        ax.scatter(b[:,0],b[:,1],s=13,marker='x',c=ORANGE,lw=.9,zorder=4)
        if i==5:
            ax.plot(x,np.zeros(21),c=BLUE,lw=2,alpha=.6)
            ax.plot(x[:10],np.zeros(10),c=ORANGE,lw=1.3)
            ax.plot(x[10:],np.zeros(11),c=ORANGE,lw=1.3)
            ax.annotate('edge removed',xy=(-.05,0),xytext=(.05,.32),arrowprops={'arrowstyle':'->','lw':.8},fontsize=8)
            ax.scatter([-.05],[0],marker='x',s=65,c='black',lw=1.8,zorder=6)
        ax.set(xlim=(-1.12,1.12),ylim=(-.38,.5),yticks=[-.25,0,.25],xticks=[-1,0,1],ylabel='$y$')
        ax.set_title(f'({chr(97+i)}) {name}',loc='left',fontsize=10)
        ax.text(.02,.95 if i==0 else .02,note,transform=ax.transAxes,fontsize=7.5,va='top' if i==0 else 'bottom',bbox={'facecolor':'white','alpha':.9,'edgecolor':'none'})
        if i==5:ax.set_xlabel('$x$ (dimensionless)')
        da,db=h0_diagram(a),h0_diagram(b)
        for diagram,sign,color in [(da,1,BLUE),(db,-1,ORANGE)]:
            for rank,death in enumerate(diagram[:,1][::-1],1):bars.plot([0,death],[sign*rank]*2,c=color,lw=.7)
        distance,_=diagram_distances(da,db)
        bars.axhline(0,c=GRAY,lw=.5);bars.set(xlim=(0,.65),ylim=(-50,50),yticks=[-40,0,40],ylabel='Signed rank')
        bars.text(.98,.92,f'$d_B={distance:.3f}$',transform=bars.transAxes,ha='right',va='top',fontsize=9)
        if i==5:bars.set_xlabel('Euclidean Rips threshold')
        bars.spines[['top','right']].set_visible(False)
        records.append(dict(case=name,n_original=len(a),n_transformed=len(b),bottleneck_unfiltered=distance))
    fig.legend(handles=[Line2D([],[],marker='o',markerfacecolor='none',c=BLUE,ls='',label='Original; barcode above zero'),
        Line2D([],[],marker='x',c=ORANGE,ls='',label='Transformed; barcode below zero')],loc='outside lower center',ncol=2)
    save(fig,'fig10_barcode_controls')
    (ROOT/'data/barcode_illustration.json').write_text(json.dumps(records,indent=2))


def sphere_axes(ax,title):
    t=np.linspace(0,2*np.pi,60);u=np.linspace(-np.pi/2,np.pi/2,16)
    ax.plot_wireframe(np.outer(np.cos(t),np.cos(u)),np.outer(np.sin(t),np.cos(u)),np.outer(np.ones_like(t),np.sin(u)),color=GRAY,lw=.3,alpha=.25)
    ax.set(xlim=(-1.1,1.1),ylim=(-1.1,1.1),zlim=(-1.1,1.1),xticks=[-1,0,1],yticks=[-1,0,1],zticks=[-1,0,1],title=title)
    ax.set_box_aspect((1,1,1));ax.tick_params(labelsize=7,pad=0);ax.view_init(20,-55)


def projection_figures():
    p=cylinder_surface(np.random.default_rng(14),400)
    qs=[np.array([0.,0,0]),np.array([1.6,0,0])];colors=[BLUE,ORANGE]
    directions=[(q-p)/np.linalg.norm(q-p,axis=1)[:,None] for q in qs]
    fig=plt.figure(figsize=(6.5,2.6),layout='constrained')
    ax=fig.add_subplot(131,projection='3d');ax.scatter(*p.T,s=1,c=GRAY,alpha=.18)
    for q,c in zip(qs,colors):
        ax.scatter(*q,s=32,c=c)
        for j in [20,60,100]:ax.plot(*np.vstack([q,p[j]]).T,c=c,alpha=.6,lw=.7)
    ax.set(title='(a) Object and test queries',xticks=[],yticks=[],zticks=[]);ax.set_box_aspect((3,2,5));ax.view_init(15,-60)
    for i,(d,c,title) in enumerate(zip(directions,colors,['(b) Interior query','(c) Exterior query'])):
        ax=fig.add_subplot(1,3,i+2,projection='3d');sphere_axes(ax,title);ax.scatter(*d.T,c=c,s=2)
    save(fig,'fig15_direction_projection')
    fig=plt.figure(figsize=(6.5,3.0),layout='constrained')
    for i,(d,c) in enumerate(zip(directions,colors)):
        ax=fig.add_subplot(1,2,i+1,projection='3d');sphere_axes(ax,['(a) Interior query','(b) Exterior query'][i])
        radial=np.hypot(d[:,0],d[:,1]);alpha=np.arctan2(d[:,2],radial)
        plane=np.column_stack([np.arctan2(d[:,1],d[:,0])*radial,alpha]);tri=Delaunay(plane).simplices
        hull=ConvexHull(plane).vertices;hull=np.roll(hull,-int(np.argmin(alpha[hull])))
        left,right,a,b=len(hull)-1,2%len(hull),0,1;closing=[]
        for _ in range(len(hull)-2):
            if alpha[hull[left]]>alpha[hull[right]]:k=right;right=(right+1)%len(hull)
            else:k=left;left=(left-1)%len(hull)
            closing.append([hull[a],hull[b],hull[k]]);a,b=b,k
        triangles=np.vstack([tri,closing]);ax.add_collection3d(Poly3DCollection(d[triangles],facecolors=c,edgecolors=c,lw=.18,alpha=.22))
    save(fig,'fig16_direction_triangulation')


def finite_slab():
    points=sample_surface('elliptic_cylinder',0);q=np.array([.3,0,0]);selected=abs(points[:,2])<=.2
    xy=points[selected,:2];center,axes=fit_ellipse(xy)
    fig=plt.figure(figsize=(6.5,3.0),layout='constrained')
    ax=fig.add_subplot(121,projection='3d');ax.scatter(*points[::8].T,s=1,c=BLUE,alpha=.08);ax.scatter(*points[selected].T,s=4,c=ORANGE)
    for z in [-.2,.2]:ax.add_collection3d(Poly3DCollection([np.array([[-1.4,-1,z],[1.4,-1,z],[1.4,1,z],[-1.4,1,z]])],alpha=.12,facecolor=GREEN))
    ax.plot([.3,.3],[0,0],[-2.4,2.4],c=ORANGE,lw=2,ls='--');ax.scatter(*q,c='black',s=24,marker='x')
    ax.quiver(*q,0,0,1,length=1,color='black');ax.text(.3,0,1.15,'$t$',fontsize=11)
    ax.set(title='(a) Finite slab normal to tangent',xticks=[],yticks=[],zticks=[-2,0,2]);ax.set_box_aspect((3,2,5));ax.view_init(15,-65)
    ax=fig.add_subplot(122);ax.scatter(*xy.T,s=6,c=ORANGE,label='Projected slab samples')
    theta=np.linspace(0,2*np.pi,300);ax.plot(1.25*np.cos(theta),.75*np.sin(theta),c=GRAY,ls=':',lw=1,label='Known boundary (illustration)')
    ax.scatter(*center,marker='+',s=100,c=GREEN,lw=2,label='Fitted contour centre')
    ax.scatter(*q[:2],marker='x',s=60,c='black',label='Skeleton intersection $q$')
    ax.annotate('',xy=center,xytext=q[:2],arrowprops={'arrowstyle':'<->','color':'black'})
    ax.set(title='(b) Project; fit without recentering',xlabel='Section coordinate $u/R$',ylabel='$v/R$',xlim=(-1.5,1.5),ylim=(-1.05,1.05),aspect='equal')
    handles,labels=ax.get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',fontsize=8,ncol=2)
    save(fig,'fig17_finite_slab')


def ellipse_examples():
    rng=np.random.default_rng(12);angle=np.linspace(0,2*np.pi,160,endpoint=False)
    uniform=np.column_stack([1.2*np.cos(angle),.75*np.sin(angle)])
    biased=np.r_[angle,rng.uniform(0,np.pi/2,160)]
    biased=np.column_stack([1.2*np.cos(biased),.75*np.sin(biased)])
    noisy=uniform+rng.normal(0,.05,uniform.shape)
    r=1+.18*np.cos(3*angle)+.1*np.sin(2*angle)
    irregular=np.column_stack([r*np.cos(angle),r*np.sin(angle)])
    fig,axes=plt.subplots(2,2,figsize=(6.5,5.0),layout='constrained',sharex=True,sharey=True)
    for i,(ax,points,title) in enumerate(zip(axes.flat,[uniform,biased,noisy,irregular],
        ['(a) Uniform ellipse: centres coincide','(b) Uneven density; same ellipse','(c) Noisy ellipse; centre detail','(d) Non-elliptic section'])):
        center,lengths,rotation=fit_ellipse(points,return_rotation=True)
        assert np.allclose(center,fit_ellipse(points)[0])
        curve=center+np.column_stack([lengths[0]*np.cos(angle),lengths[1]*np.sin(angle)])@rotation.T
        ax.scatter(*points.T,s=4,c=BLUE,alpha=.45,label='Observed section')
        ax.plot(*curve.T,c=ORANGE,lw=1.2,ls='--',label='Fitted ellipse')
        mean=points.mean(axis=0)
        ax.scatter(*mean,marker='s',facecolors='none',edgecolors=GREEN,s=70,lw=1.3,label='Arithmetic mean')
        ax.scatter(*center,c=ORANGE,marker='+',s=90,lw=1.5,label='Fitted centre')
        if i<3:ax.scatter(0,0,c='black',marker='x',s=45,label='Known ellipse centre')
        ax.set(xlim=(-1.55,1.55),ylim=(-1.3,1.3),aspect='equal',title=title,xlabel='$u/R$',ylabel='$v/R$');ax.grid(alpha=.12)
        if i==2:
            zoom=ax.inset_axes([.64,.06,.32,.35]);zoom.scatter(*mean,marker='s',facecolors='none',edgecolors=GREEN,s=40)
            zoom.scatter(*center,c=ORANGE,marker='+',s=45);zoom.scatter(0,0,c='black',marker='x',s=30)
            zoom.set(xlim=(-.04,.04),ylim=(-.04,.04),xticks=[-.04,.04],yticks=[-.04,.04]);zoom.tick_params(labelsize=6);zoom.set_title('Centre detail',fontsize=7)
    handles,labels=axes.flat[0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=8)
    save(fig,'fig20_ellipse_examples')


def rips_example():
    from itertools import combinations
    import gudhi
    points=np.array([[0.,0.],[1.4,0],[1.4,1.],[0,1.]])
    full=gudhi.RipsComplex(points=points).create_simplex_tree(max_dimension=3);full.persistence()
    fig,axes=plt.subplots(1,3,figsize=(6.5,2.3),layout='constrained')
    for ax,epsilon in zip(axes,[.9,1.45,1.75]):
        for simplex in combinations(range(4),3):
            p=points[list(simplex)]
            if max(np.linalg.norm(a-b) for a,b in combinations(p,2))<=epsilon:
                ax.fill(*p.T,c=ORANGE,alpha=.15)
        for a,b in combinations(range(4),2):
            if np.linalg.norm(points[a]-points[b])<=epsilon:ax.plot(*points[[a,b]].T,c=BLUE,lw=1.5)
        ax.scatter(*points.T,c='black',s=24,zorder=4)
        counts=[]
        for dim in [0,1]:
            bars=full.persistence_intervals_in_dimension(dim)
            counts.append(int(np.sum((bars[:,0]<=epsilon)&(bars[:,1]>epsilon))))
        ax.set(xlim=(-.2,1.6),ylim=(-.2,1.2),aspect='equal',xlabel='$x$',title=f'$\\epsilon={epsilon:g}$\n$\\beta_0={counts[0]},\\ \\beta_1={counts[1]}$')
        ax.set_xticks([0,1.4]);ax.set_yticks([0,1.]);ax.tick_params(labelsize=8)
    save(fig,'fig21_rips_filtration')


if __name__=='__main__':
    h0_controls();projection_figures();finite_slab();ellipse_examples();rips_example()
    print('Generated explicit H0, query projection, triangulation and finite-slab diagrams.')
