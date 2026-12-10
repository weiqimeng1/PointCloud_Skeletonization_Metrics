# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Add the representation workflow and diagnostic meanings to Figure 1.
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Focus the main-text diagnostic map on the unperturbed and local-excursion cases.
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Use shared geometry axes, explicit coincident-series labels, distinct curve encodings and logarithmic timing axes after a full figure audit.
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Show the ideal finite cylinder axis in the representation overview rather than a deliberately corrupted skeleton.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Reflow multi-panel scientific figures for legibility at the journal text width.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Clarify undefined samples and stabilize near-zero coordinate display in local diagnostic plots.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Generate vector publication figures from recorded experiments with explicit score definitions and uncertainty.
from pathlib import Path
import json,csv,string
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from geometry import cylinder_surface,line_skeleton,corrupt

ROOT=Path(__file__).resolve().parent
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73';PURPLE='#CC79A7';GRAY='#777777'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':10,
    'axes.labelsize':10,'legend.fontsize':9,'pdf.fonttype':42,'ps.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':220})
RAW=json.loads((ROOT/'data/controlled_raw.json').read_text())
SPECIAL=json.loads((ROOT/'data/special.json').read_text())


def save(fig,name):
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight')
    fig.savefig(FIG/(name+'.png'),bbox_inches='tight')
    plt.close(fig)


def response(ax,condition,metric,color,label,delta=False):
    rows=[x for x in RAW if x['condition']==condition]
    levels=sorted(set(x['level'] for x in rows))
    mean,sd=[],[]
    baselevel=1024 if condition=='density' else 0
    base={x['seed']:x[metric] for x in rows if x['level']==baselevel}
    for level in levels:
        values=[]
        for x in rows:
            if x['level']!=level or x[metric] is None:continue
            value=x[metric]
            if delta:
                if base[x['seed']] is None:continue
                value-=base[x['seed']]
            values.append(value)
        mean.append(np.mean(values) if values else np.nan)
        sd.append(np.std(values,ddof=1) if len(values)>1 else 0)
    ax.errorbar(levels,mean,yerr=sd,marker={'#0072B2':'o','#D55E00':'s','#009E73':'^','#CC79A7':'D'}.get(color,'o'),
        ls={'#0072B2':'-','#D55E00':'--','#009E73':'-.'}.get(color,'-'),markersize=3,lw=1.3,capsize=2,color=color,label=label)
    ax.grid(alpha=.16)
    return np.array(mean)


def overview():
    surface=cylinder_surface(np.random.default_rng(0),1024)
    base,edges=line_skeleton(count=13)
    fig=plt.figure(figsize=(7.3,4.1),layout='constrained')
    grid=fig.add_gridspec(3,3,height_ratios=(.22,2.65,.85))
    workflow=fig.add_subplot(grid[0,:]);workflow.axis('off')
    workflow.text(.5,.5,r'Observed point cloud  $\rightarrow$  skeletonisation  $\rightarrow$  point set or curve graph',
                  ha='center',va='center',fontsize=10)
    for i,(title,points,e) in enumerate([('Observed boundary $P_o$',surface,None),
        ('Axial skeletal points\n$P_s$',base,None),('Axial curve graph\n$G_s=(V,E)$',base,edges)]):
        ax=fig.add_subplot(grid[1,i],projection='3d')
        ax.scatter(*surface[::3].T,s=1.5,c=BLUE,alpha=.12)
        if i==0:ax.scatter(*points[::2].T,s=2,c=BLUE,alpha=.6)
        else:
            ax.scatter(*points.T,s=12,c=ORANGE,zorder=4,depthshade=False)
            if e is not None:
                for edge in e:ax.plot(*points[edge].T,c=ORANGE,lw=1.5)
        ax.set(xlabel='$x/R$',ylabel='$y/R$',zlabel='$z/R$',title=f'({string.ascii_lowercase[i]}) {title}')
        ax.set(xlim=(-1.15,1.15),ylim=(-1.15,1.15),zlim=(-3.2,3.2))
        ax.set_xticks([-1,0,1]);ax.set_yticks([-1,0,1])
        ax.set_zticks([-3,0,3])
        ax.tick_params(labelsize=7,pad=0)
        ax.set_xlabel('');ax.set_ylabel('');ax.set_zlabel('$z/R$',fontsize=8,labelpad=1)
        ax.text2D(.15,-.02,'$x/R$',transform=ax.transAxes,fontsize=8)
        ax.text2D(.87,-.02,'$y/R$',transform=ax.transAxes,fontsize=8)
        ax.set_box_aspect([2.5,2.5,6]);ax.view_init(18,-60)
    guide=fig.add_subplot(grid[2,:]);guide.axis('off')
    metrics=[
        (.025,.76,r'$H_0$ topological similarity','Point-set connectivity across distance scales'),
        (.53,.76,'Boundedness','Directional coverage around a skeletal sample'),
        (.025,.30,'Centredness','Local balance or offset from a fitted centre'),
        (.53,.30,'Smoothness','Changes in direction along a branch'),
    ]
    guide.axhline(.96,color='.82',lw=.75)
    for x,y,name,meaning in metrics:
        guide.text(x,y,name,ha='left',va='center',fontsize=9.5,fontweight='bold')
        guide.text(x,y-.20,meaning,ha='left',va='center',fontsize=8.5)
    save(fig,'fig01_representations')


def defect_response():
    fig,axes=plt.subplots(3,2,figsize=(6.5,8.1),layout='constrained')
    for ax,kind,title in zip(axes.flat,['offset','excursion','kink','jitter','gap','edge_cut'],
        ['Off-centre displacement','Local excursion','Local triangular kink','Vertex jitter','Geometric gap','Edge deletion; fixed vertices']):
        if kind in ['gap','edge_cut']:
            response(ax,kind,'h0_baseline_db',BLUE,'Point-set $H_0$')
            ax.set_ylabel('$d_B$ (normalized units)')
            other=ax.twinx();response(other,kind,'graph_components',ORANGE,'Graph components')
            other.set_ylabel('Connected components');other.spines['right'].set_visible(True)
            ax.legend(loc='upper left',fontsize=8)
            other.legend(loc='lower right',fontsize=8)
            ax.set_ylim(bottom=0)
        else:
            response(ax,kind,'enclosure_mean',BLUE,'Boundedness: geometric approximation')
            response(ax,kind,'centredness_mean',ORANGE,'Centredness: checked cross-section')
            response(ax,kind,'smoothness_revised',GREEN,'Smoothness: fixed-scale directed turns')
            ax.set_ylim(-.05,1.08);ax.set_ylabel('Mean local diagnostic')
        ax.set_title(title)
        ax.set_xlabel('Edges removed' if kind=='edge_cut' else ('Gap width / $R$' if kind=='gap' else ('Noise SD / $R$' if kind=='jitter' else 'Defect magnitude / $R$')))
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,['Boundedness','Conditional centredness','Directed smoothness'],loc='outside lower center',ncol=3)
    fig.suptitle('Fixed cloud; skeleton defects\nMean $\pm$ SD; 20 paired seeds',fontsize=11)
    save(fig,'fig02_controlled_defects')


def observations():
    fig,axes=plt.subplots(3,3,figsize=(6.8,7.0),layout='constrained')
    for col,kind,title,xlabel in zip(range(3),['density','noise','missing_sector'],
        ['Point density','Observation\nnoise','Missing angular\nsector'],['Boundary points','Noise SD / $R$','Removed fraction']):
        response(axes[0,col],kind,'enclosure_mean',BLUE,'Boundedness')
        response(axes[0,col],kind,'centredness_mean',ORANGE,'Centre (valid)')
        axes[0,col].set_ylim(-.03,1.06);axes[0,col].set_title(title)
        response(axes[1,col],kind,'centredness_valid_fraction',PURPLE,'Valid fraction')
        axes[1,col].set_ylim(-.03,1.06)
        response(axes[2,col],kind,'h0_db',BLUE,'$H_0$ distance')
        for row in range(3):axes[row,col].set_xlabel(xlabel)
    for row,label in enumerate(['Mean score','Valid fraction','$d_B$ (normalized)']):axes[row,0].set_ylabel(label)
    axes[0,0].legend(loc='lower right');axes[1,0].legend();axes[2,0].legend()
    axes[0,2].annotate('Undefined at 0.5',xy=(.5,.87),ha='right',fontsize=8,color=ORANGE)
    fig.suptitle('Fixed skeleton; observation sensitivity\nMean $\pm$ SD; 20 seeds',fontsize=11)
    save(fig,'fig03_observation_sensitivity')


def definition_checks():
    fig,axes=plt.subplots(2,2,figsize=(6.3,5.8),layout='constrained')
    r=SPECIAL['turns'];x=[p['turn_degrees'] for p in r]
    axes[0,0].plot(x,[p['legacy'] for p in r],c=ORANGE,label='Legacy folded')
    axes[0,0].plot(x,[p['revised'] for p in r],c=GREEN,label='Directed turn')
    axes[0,0].set(xlabel='Turning angle (degrees)',ylabel='Local smoothness',title='(a) Straight to reversal');axes[0,0].legend()
    r=SPECIAL['subdivision'];x=[p['subdivisions'] for p in r]
    axes[0,1].plot(x,[p['legacy'] for p in r],'o-',c=ORANGE,label='Legacy average')
    axes[0,1].plot(x,[p['revised'] for p in r],'s-',c=GREEN,label='Fixed arc step $h=0.15R$')
    axes[0,1].set(xlabel='Subdivisions per edge',ylabel='Global smoothness',title='(b) Unchanged polyline');axes[0,1].legend()
    for ax,kind,title in [(axes[1,0],'arc_gap','(c) Removing a circular arc'),(axes[1,1],'resampling','(d) Resampling an intact circle')]:
        r=[x for x in SPECIAL['loop'] if x['kind']==kind]
        for key,color in [('h0',BLUE),('h1',PURPLE)]:ax.plot([p['level'] for p in r],[p[key] for p in r],'o-',c=color,label='$H_'+key[-1]+'$')
        ax.set(xlabel='Removed arc angle (degrees)' if kind=='arc_gap' else 'Point count',ylabel='$d_B$ to 96-point intact circle',title=title);ax.legend()
    for ax in axes.flat:ax.grid(alpha=.16)
    save(fig,'fig04_definition_and_topology_checks')


def rotations():
    fig,axes=plt.subplots(1,2,figsize=(6.3,3.4),layout='constrained')
    for i in range(5):
        r=[x for x in SPECIAL['rotation'] if x['query']==i]
        color=[BLUE,GREEN,ORANGE,PURPLE,GRAY][i]
        label=['Interior centre','Interior near wall','Exterior near wall','Exterior far','Exterior beyond cap'][i]
        axes[0].plot([x['seed'] for x in r],[x['legacy_enclosure'] for x in r],'.-',color=color,label=label)
        if i in [0,2]:
            axes[1].plot([x['seed'] for x in r],[abs(x['winding']) for x in r],'.-',color=color)
    axes[0].axhline(.75,c='k',ls='--',lw=.8,label='Operating threshold 0.75')
    axes[0].set(xlabel='Rigid-rotation trial',ylabel='Boundedness',title='(a) Planar approximation')
    axes[1].set(xlabel='Rigid-rotation trial',ylabel='Absolute winding number',title='(b) Known closed mesh')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside lower center',ncol=2,fontsize=8)
    axes[1].text(.5,.88,'Both interior queries: 1',transform=axes[1].transAxes,ha='center',fontsize=9)
    axes[1].text(.5,.09,'All three exterior queries: 0',transform=axes[1].transAxes,ha='center',fontsize=9)
    axes[1].set_ylim(-.08,1.08)
    for ax in axes:ax.grid(alpha=.16)
    save(fig,'fig05_enclosure_rotation_control')


def threshold_sensitivity():
    fig,axes=plt.subplots(1,2,figsize=(6.3,3.4),layout='constrained')
    thresholds=[.5,.6,.7,.75,.8,.9]
    for ax,field,title in zip(axes,['beta_local','c_local'],['Boundedness','Conditional centredness']):
        grouped=[]
        for level,color in [(0,BLUE),(.5,GREEN),(1.,ORANGE),(1.25,PURPLE)]:
            rows=[x for x in RAW if x['condition']=='offset' and x['level']==level]
            scores=[]
            for th in thresholds:
                fractions=[]
                for row in rows:
                    valid=np.array([v for v in row[field] if v is not None])
                    if len(valid):fractions.append(np.mean(valid>=th))
                scores.append(np.mean(fractions) if fractions else np.nan)
            existing=next((r for r in grouped if np.allclose(r[0],scores,equal_nan=True)),None)
            if existing is None:grouped.append([scores,[level],color])
            else:existing[1].append(level)
        for i,(scores,levels,color) in enumerate(grouped):
            label='Offset '+', '.join(f'{level:g}R' for level in levels)
            ax.plot(thresholds,scores,marker=['o','s','^','D'][i],ls=['-','--','-.',':'][i],c=color,label=label)
        ax.set(xlabel='Operating threshold',ylabel='Fraction exceeding threshold',ylim=(-.04,1.04),title=title)
        ax.grid(alpha=.16);ax.legend(fontsize=8)
    save(fig,'fig06_threshold_sensitivity')


def local_maps():
    rows=[next(x for x in RAW if x['seed']==0 and x['condition']==kind and x['level']==level)
          for kind,level in [('offset',0),('excursion',1.5)]]
    fig,axes=plt.subplots(2,2,figsize=(6.5,4.0),layout='constrained',sharex=True,sharey=True)
    cmap=plt.get_cmap('viridis')
    for col,(row,title) in enumerate(zip(rows,['Unperturbed','Excursion $1.5R$'])):
        q=np.asarray(row['queries'])
        for ax,field in zip(axes[:,col],['beta_local','c_local']):
            val=np.array([np.nan if x is None else x for x in row[field]])
            valid=np.isfinite(val)
            ax.plot(q[:,2],q[:,0],c=GRAY,lw=.6,alpha=.4)
            sc=ax.scatter(q[valid,2],q[valid,0],c=val[valid],vmin=0,vmax=1,cmap=cmap,s=26)
            ax.scatter(q[~valid,2],q[~valid,0],c=PURPLE,marker='x',s=30)
            ax.set(xlabel='$z$ (normalized units)',ylabel='$x$ (normalized units)')
            ax.set_ylim(-.08,.45);ax.axhline(0,c='black',ls='--',lw=.5,alpha=.4)
            ax.grid(alpha=.12)
        axes[0,col].set_title(title)
        axes[1,col].set_title(f'Valid: {row["centredness_valid_fraction"]:.0%}')
    axes[0,0].text(.02,.95,'Boundedness',transform=axes[0,0].transAxes,va='top')
    axes[1,0].text(.02,.95,'Centredness',transform=axes[1,0].transAxes,va='top')
    fig.colorbar(sc,ax=axes.ravel().tolist(),label='Local diagnostic score',shrink=.85)
    fig.legend(handles=[Line2D([0],[0],marker='x',color=PURPLE,ls='',label='Undefined / insufficient support')],loc='outside lower center')
    save(fig,'fig07_local_diagnostics')


def timing():
    path=ROOT/'data/performance.json'
    if not path.exists():return
    data=json.loads(path.read_text());r=data['rows']
    fig,axes=plt.subplots(1,2,figsize=(6.5,3.8),layout='constrained')
    for key,color,label in [('gudhi_rips_seconds',ORANGE,'GUDHI Rips $H_0$'),('mst_cpu_seconds',BLUE,'SciPy exact MST $H_0$'),('ripser_h0_seconds',GREEN,'Ripser $H_0$'),('cuda_distance_plus_cpu_mst_seconds',PURPLE,'CUDA distances + CPU MST')]:
        if key in r[0]:axes[0].plot([x['n'] for x in r],[x[key] for x in r],'o-',c=color,label=label)
    axes[0].set(xlabel='Input points',ylabel='Median wall time (seconds)',title='(a) End-to-end; 3 repeats');axes[0].legend(fontsize=8)
    axes[0].set_xscale('log',base=2);axes[0].set_yscale('log')
    axes[0].set_xticks([x['n'] for x in r],labels=[str(x['n']) for x in r])
    axes[0].grid(alpha=.15,which='both')
    p=data['parallel_test']
    axes[1].bar(['Serial','4 CPU workers'],[p['serial_seconds'],p['parallel_seconds_including_spawn']],color=[BLUE,GREEN])
    axes[1].set(ylabel='Wall time (seconds)',title=f'(b) {p["tasks"]} trials; spawn included')
    axes[1].text(.5,.95,f'{p["speedup"]:.2f}x measured speedup',transform=axes[1].transAxes,ha='center',va='top')
    save(fig,'fig08_computational_performance')


if __name__=='__main__':
    for f in [overview,defect_response,observations,definition_checks,rotations,threshold_sensitivity,local_maps,timing]:f()
    print('Generated',len(list(FIG.glob('*.pdf'))),'vector figures')
