# Modification history:
# 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Illustrate parallel tangent planes with passing and failing opposing friction-cone checks.
# 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Enforce and verify equal data scaling and matching ticks for both Fig. 20 contact panels.
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Report paired geometric contact outcomes and draw contact normals/plane traces at a common scale.
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from scipy.spatial import cKDTree
from run_grasp_geometry import sample_surface,frame,fit_slice,design,estimate_normals

ROOT=Path(__file__).resolve().parent
SHAPES=['circular_cylinder','elliptic_cylinder','asymmetric_extrusion']
LABELS=['Circular','Elliptic','Asymmetric']
COLORS=['#0072B2','#D55E00','#009E73']
plt.rcParams.update({'font.size':10,'axes.titlesize':10,'axes.labelsize':9,'pdf.fonttype':42})


def save(fig,path):
    fig.savefig(path.with_suffix('.pdf'),bbox_inches='tight');fig.savefig(path.with_suffix('.png'),bbox_inches='tight',dpi=250);plt.close(fig)


def friction_cone_example(ax,angle_degrees,passes):
    half_angle=np.degrees(np.arctan(.5))
    assert (angle_degrees<=half_angle)==passes
    span=1.6
    rise=span*np.tan(np.radians(angle_degrees))
    left=np.array([-span/2,-rise/2]);right=-left
    chord=(right-left)/np.linalg.norm(right-left)
    for contact,sign,axis_angle,subscript in [(left,1,0,'-'),(right,-1,180,'+')]:
        x,y=contact
        ax.plot([x,x],[y-.42,y+.42],color=COLORS[2],lw=1.5)
        ax.add_patch(Wedge(contact,.67,axis_angle-half_angle,axis_angle+half_angle,
                           facecolor='#BCE3F3',edgecolor=COLORS[0],lw=.9))
        ax.plot([x,x+.64*sign],[y,y],color=COLORS[0],lw=.7,ls=':')
        ax.plot(x,y,'o',color='black',ms=3)
        ax.text(x-.1*sign,y+.15,f'$c_{subscript}$',ha='right' if sign==1 else 'left',fontsize=9)
        ax.annotate('',xy=contact+.55*sign*chord,xytext=contact,
                    arrowprops=dict(arrowstyle='-|>',color=COLORS[1],lw=1.25))
    ax.plot(*np.vstack([left,right]).T,color=COLORS[1],ls='--',lw=.9)
    ax.set(xlim=(-1.2,1.2),ylim=(-.84,.84))
    ax.set_aspect('equal',adjustable='box')
    ax.set_axis_off()
    outcome='inside both cones' if passes else 'outside both cones'
    ax.set_title(f"({'c' if passes else 'd'}) {angle_degrees}$^\\circ$: {outcome}")


def contact_illustration(results):
    p=sample_surface('elliptic_cylinder',0);b,t=frame(0,0)
    fig,panels=plt.subplots(2,2,figsize=(6.5,4.9),layout='constrained',height_ratios=[1,.72])
    axes=panels[0]
    axes[1].sharex(axes[0]);axes[1].sharey(axes[0])
    axes[1].tick_params(labelleft=False)
    for ax,offset,title in zip(axes,[0,.5],['(a) Axial origin','(b) Offset origin: $0.5R$']):
        q=np.array([offset,0.,0.]);coef,xy,_=fit_slice(p,q,t,b)
        theta=np.linspace(0,2*np.pi,400);r=design(theta)@coef;curve=q[:2]+np.column_stack([r*np.cos(theta),r*np.sin(theta)])
        ax.scatter(*(xy+q[:2]).T,c='#777777',s=3,alpha=.45)
        ax.plot(*curve.T,c=COLORS[0],lw=1.3,label='Fitted contour')
        a=np.array([np.pi/4,5*np.pi/4]);r=design(a)@coef
        contacts=q+np.column_stack([r*np.cos(a),r*np.sin(a)])@b.T
        normals=estimate_normals(p,cKDTree(p),contacts,q,t)
        ax.plot(*contacts[:,:2].T,c=COLORS[1],lw=1.3,ls='--',label='Closing chord')
        ax.scatter(*q[:2],c='black',marker='x',s=55,label='Skeleton intersection')
        for i,(c,n) in enumerate(zip(contacts,normals)):
            ax.scatter(*c[:2],s=45,c=COLORS[1],marker=['o','s'][i],zorder=5)
            n2=n[:2]/np.linalg.norm(n[:2]);v=np.array([-n2[1],n2[0]])
            ax.plot(*np.vstack([c[:2]-.35*v,c[:2]+.35*v]).T,c=COLORS[2],lw=1.8)
            ax.arrow(*c[:2],*(.35*n2),head_width=.05,color=COLORS[2],length_includes_head=True)
        ax.set(title=title,xlabel='$x/R$',ylabel='$y/R$',xticks=np.arange(-1.5,1.6,.5),yticks=np.arange(-1,1.1,.5),
            xlim=(-1.65,1.65),ylim=(-1.15,1.15))
        ax.set_aspect('equal',adjustable='box',anchor='C')
        ax.grid(alpha=.12)
    handles,labels=axes[0].get_legend_handles_labels()
    from matplotlib.lines import Line2D
    handles.append(Line2D([],[],c=COLORS[2],label='Local plane traces and outward normals'))
    handles.append(Wedge((0,0),1,0,45,facecolor='#BCE3F3',edgecolor=COLORS[0],label='Friction cone (section)'))
    friction_cone_example(panels[1,0],15,True)
    friction_cone_example(panels[1,1],35,False)
    fig.legend(handles=handles,loc='outside lower center',ncol=2,fontsize=8)
    fig.canvas.draw()
    scales=[]
    for ax in panels.flat:
        origin,x_unit,y_unit=ax.transData.transform([(0,0),(1,0),(0,1)])
        sx=np.linalg.norm(x_unit-origin);sy=np.linalg.norm(y_unit-origin)
        np.testing.assert_allclose(sx,sy,rtol=1e-10)
        scales.append(sx)
    np.testing.assert_allclose(scales[0],scales[1],rtol=1e-10)
    np.testing.assert_allclose(scales[2],scales[3],rtol=1e-10)
    save(fig,results/'figures/fig18_grasp_contacts')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--results',type=Path,default=ROOT);parser.add_argument('--paper-dir',type=Path,default=ROOT.parent/'manuscript_revision');args=parser.parse_args()
    raw=json.loads((args.results/'data/grasp_geometry_raw.json').read_text());summary=[]
    for shape in SHAPES:
        for condition,levels in [('reference',[0]),('offset',[.25,.5,.75]),('tilt',[15,30,45])]:
            for level in levels:
                rows=[r for r in raw if r['shape']==shape and r['condition']==condition and r['offset']+r['tilt']==level]
                record=dict(shape=shape,condition=condition,level=level,n=len(rows));assert len(rows)==20
                baseline={r['seed']:r['candidate_fraction'] for r in raw if r['shape']==shape and r['condition']=='reference'}
                for field in ['candidate_fraction','fit_valid_fraction','predicted_fraction','verified_precision','mean_plane_angle_degrees','mean_surface_residual','ellipse_centredness','ellipse_centredness_valid_fraction']:
                    values=[r[field] for r in rows if r[field] is not None]
                    record[field]=dict(mean=float(np.mean(values)) if values else None,sd=float(np.std(values,ddof=1)) if len(values)>1 else None,n=len(values))
                delta=[r['candidate_fraction']-baseline[r['seed']] for r in rows];record['paired_delta']=dict(mean=float(np.mean(delta)),sd=float(np.std(delta,ddof=1)))
                summary.append(record)
    sensitivity={key:float(np.mean([r['sensitivity'][key] for r in raw])) for key in raw[0]['sensitivity']}
    (args.results/'data/grasp_geometry_summary.json').write_text(json.dumps(dict(summary=summary,sensitivity_equal_weight_all_conditions=sensitivity),indent=2))
    fig,axes=plt.subplots(2,2,figsize=(6.5,5.8),layout='constrained')
    for col,(condition,levels,xlabel) in enumerate([('offset',[0,.25,.5,.75],'Skeleton offset / $R$'),('tilt',[0,15,30,45],'Tangent tilt (degrees)')]):
        for shape,label,color,marker in zip(SHAPES,LABELS,COLORS,['o','s','^']):
            rows=[next(r for r in summary if r['shape']==shape and r['condition']==('reference' if x==0 else condition) and r['level']==x) for x in levels]
            for ax,field in zip(axes[:,col],['candidate_fraction','ellipse_centredness']):
                ax.errorbar(levels,[r[field]['mean'] for r in rows],yerr=[r[field]['sd'] for r in rows],c=color,marker=marker,label=label,capsize=2,lw=1.2)
                ax.set(xlabel=xlabel,ylim=(-.04,1.04));ax.grid(alpha=.15)
        axes[0,col].set_title(['(a) Fixed cloud; origin offset','(b) Fixed cloud; tangent error'][col])
        axes[1,col].set_title(['(c) Ellipse centredness under offset','(d) Ellipse centredness under tilt'][col])
    axes[1,1].text(.5,.58,'Centred sections can still\nyield poor contact geometry',transform=axes[1,1].transAxes,ha='center',fontsize=9)
    axes[0,0].set_ylabel('Verified candidate fraction');axes[1,0].set_ylabel('Conditional centredness')
    handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=3,fontsize=9)
    save(fig,args.results/'figures/fig19_grasp_response');contact_illustration(args.results)
    lines=[r'% Modification history:',r'% 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Export measured normalized contact geometry outcomes.',r'\begin{table}[tbp]\centering\footnotesize',r'\caption{Geometric contact-candidate fractions, mean $\pm$ SD across 20 seeds per shape. Each case contains 72 proposed pairs. Invalid slice fits count as failures. These are geometric candidates, not physical grasp-success rates.}',r'\label{tab:grasp_geometry}',r'\begin{tabularx}{\linewidth}{Yccc}\toprule Section & Axial reference & Offset $0.75R$ & Tilt $45^\circ$\\\midrule']
    for shape,label in zip(SHAPES,LABELS):
        cells=[label]
        for condition,level in [('reference',0),('offset',.75),('tilt',45)]:
            row=next(r for r in summary if r['shape']==shape and r['condition']==condition and r['level']==level)['candidate_fraction'];cells.append('$%.3f\\pm%.3f$'%(row['mean'],row['sd']))
        lines.append(' & '.join(cells)+r'\\')
    lines.append(r'\bottomrule\end{tabularx}\end{table}');args.paper_dir.mkdir(parents=True,exist_ok=True)
    (args.paper_dir/'revision_grasp_table.tex').write_text('\n'.join(lines),encoding='utf8')
    print('Grasp geometry report:',len(raw),'cases; sensitivity',sensitivity)


if __name__=='__main__':main()
