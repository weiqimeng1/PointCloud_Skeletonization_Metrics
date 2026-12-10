# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Recompute explicit H0 controls while restoring the boundary-to-axis illustration.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Add paired environment-level bootstrap summaries and reproducible navigation figures.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Shorten figure titles to avoid clipping at manuscript width.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Bootstrap shared-seed blocks jointly across held-out families.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Stack navigation panels and barcode cases to preserve readable type at journal width.
import json,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from metrics import h0_diagram

ROOT=Path(__file__).resolve().parent
BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73'
plt.rcParams.update({'font.size':10,'pdf.fonttype':42})


def interval(values,rng):
    values=np.asarray(values)
    bootstrap=values[rng.integers(len(values),size=(10000,len(values)))].mean(axis=1)
    return [float(x) for x in np.quantile(bootstrap,[.025,.975])]


def main():
    rows=json.loads((ROOT/'data/navigation_selections.json').read_text())
    candidates=json.loads((ROOT/'data/navigation_raw.json').read_text())
    methods=['default','shortest_graph','enclosure','centredness','smoothness','diagnostic_vector']
    summary=[];rng=np.random.default_rng(20261121)
    for scene in ['straight','bend','fork','loop','held_out']:
        for method in methods:
            picked=sorted([r for r in rows if r['method']==method and
                (r['scene']==scene or (scene=='held_out' and r['split']=='test'))],key=lambda r:(r['scene'],r['seed']))
            baseline=sorted([r for r in rows if r['method']=='default' and
                (r['scene']==scene or (scene=='held_out' and r['split']=='test'))],key=lambda r:(r['scene'],r['seed']))
            values=np.array([r['success_rate'] for r in picked]);delta=values-np.array([r['success_rate'] for r in baseline])
            # Families reuse a seed's geometric random draws. Preserve this
            # dependence instead of bootstrapping all 40 environments independently.
            seeds=sorted({r['seed'] for r in picked})
            blocks=np.array([np.mean([v for r,v in zip(picked,values) if r['seed']==seed]) for seed in seeds])
            delta_blocks=np.array([np.mean([v for r,v in zip(picked,delta) if r['seed']==seed]) for seed in seeds])
            summary.append(dict(scene=scene,method=method,n_environments=len(values),success=float(values.mean()),
                n_bootstrap_blocks=len(seeds),success_ci95=interval(blocks,rng),paired_delta=float(delta.mean()),delta_ci95=interval(delta_blocks,rng)))
    result=dict(bootstrap_replicates=10000,resampling_unit='seed block, preserving shared-seed dependence across families; not individual queries',
        candidate_count=len(candidates),failed_candidates=sum(r['extraction_failed'] for r in candidates),
        iteration_cap_candidates=sum(not r.get('algorithm_stopped',True) for r in candidates),summary=summary)
    (ROOT/'data/navigation_summary.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    fig,axes=plt.subplots(2,1,figsize=(6.3,6.2),layout='constrained')
    scenes=['straight','bend','fork','loop'];x=np.arange(4)
    for offset,method,color,label in [(-.17,'default',BLUE,'Default radius 0.075'),(.17,'diagnostic_vector',ORANGE,'Predeclared diagnostic rule')]:
        selected=[next(r for r in summary if r['scene']==scene and r['method']==method) for scene in scenes]
        means=np.array([r['success'] for r in selected]);ci=np.array([r['success_ci95'] for r in selected]).T
        axes[0].bar(x+offset,means,width=.32,color=color,label=label)
        axes[0].errorbar(x+offset,means,yerr=np.maximum(0,np.vstack([means-ci[0],ci[1]-means])),fmt='none',color='black',capsize=3,lw=1)
    axes[0].set(xticks=x,xticklabels=['Straight\nDevelopment','Bend\nDevelopment','Fork\nHeld out','Loop\nHeld out'],
        ylim=(0,1.07),ylabel='Route success rate',title='(a) Per family; 20 environments; 95% CI')
    axes[0].legend(fontsize=9,loc='lower left')
    held=[next(r for r in summary if r['scene']=='held_out' and r['method']==m) for m in methods[1:]]
    mean=np.array([r['paired_delta'] for r in held]);ci=np.array([r['delta_ci95'] for r in held]).T
    axes[1].errorbar(mean,np.arange(5),xerr=np.maximum(0,np.vstack([mean-ci[0],ci[1]-mean])),fmt='o',color=ORANGE,capsize=3)
    axes[1].axvline(0,color='gray',ls='--',lw=.8)
    axes[1].set(yticks=np.arange(5),yticklabels=['Shortest graph','Boundedness','Centredness × valid fraction','Smoothness','Diagnostic rule'],
        xlabel='Paired difference from default',title='(b) Held out; 40 environments; 95% CI')
    fig.savefig(ROOT/'figures/fig09_navigation.pdf');fig.savefig(ROOT/'figures/fig09_navigation.png',dpi=220);plt.close(fig)
    print(json.dumps(next(r for r in summary if r['scene']=='held_out' and r['method']=='diagnostic_vector')))
    print('Failed candidates:',result['failed_candidates'])


def barcodes():
    from illustrate_revision_methods import h0_controls
    h0_controls()


if __name__=='__main__':main();barcodes()
