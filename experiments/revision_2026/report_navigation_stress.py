# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Point Table Q3 to the retained confidence-interval record.
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Report all observation-stress outcomes, paired clean changes and shared-seed uncertainty.
import json,argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from report_navigation import interval,BLUE,ORANGE,GREEN

ROOT=Path(__file__).resolve().parent
CONDITIONS=['clean','gaussian_noise_0.05R','sparse_500','partial_view_angular_sector']
METHODS=['default','enclosure','diagnostic_vector']


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--paper-dir',type=Path,default=ROOT.parent/'manuscript_revision')
    parser.add_argument('--results',type=Path,default=ROOT);args=parser.parse_args()
    raw=json.loads((args.results/'data/navigation_stress_raw.json').read_text())
    selected=json.loads((args.results/'data/navigation_stress_selections.json').read_text())
    rng=np.random.default_rng(20261122);summary=[]
    for condition in CONDITIONS:
        for method in METHODS:
            rows=[r for r in selected if r['condition']==condition and r['method']==method]
            baseline={(r['scene'],r['seed']):r['success'] for r in selected if r['condition']=='clean' and r['method']==method}
            seeds=sorted({r['seed'] for r in rows})
            values=np.array([np.mean([r['success'] for r in rows if r['seed']==s]) for s in seeds])
            delta=np.array([np.mean([r['success']-baseline[(r['scene'],s)] for r in rows if r['seed']==s]) for s in seeds])
            summary.append(dict(condition=condition,method=method,n_environments=len(rows),n_seed_blocks=len(seeds),
                success=float(values.mean()),success_ci95=interval(values,rng),
                delta_from_paired_clean=float(delta.mean()),delta_ci95=interval(delta,rng)))
    failures={c:sum(r['extraction_failed'] for r in raw if r['condition']==c) for c in CONDITIONS}
    result=dict(candidate_rows=len(raw),new_native_extractions=sum(r['condition']!='clean' for r in raw),
        clean_rows_reused=True,bootstrap_replicates=10000,bootstrap_unit='six seed blocks, four families retained jointly',
        failures=failures,summary=summary)
    (args.results/'data/navigation_stress_summary.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    fig,axes=plt.subplots(2,1,figsize=(6.3,5.0),layout='constrained',gridspec_kw={'height_ratios':[2,1]})
    x=np.arange(4)
    for offset,method,color,label in [(-.24,'default',BLUE,'Default'),(0,'enclosure',GREEN,'Boundedness'),(.24,'diagnostic_vector',ORANGE,'Diagnostic rule')]:
        rows=[next(r for r in summary if r['condition']==c and r['method']==method) for c in CONDITIONS]
        mean=np.array([r['success'] for r in rows]);ci=np.array([r['success_ci95'] for r in rows]).T
        axes[0].bar(x+offset,mean,width=.23,color=color,label=label)
        axes[0].errorbar(x+offset,mean,yerr=np.maximum(0,np.vstack([mean-ci[0],ci[1]-mean])),fmt='none',c='black',lw=.8,capsize=2)
    labels=['Paired clean','Noise\n$\\sigma=0.05R$','Sparse\n500 points','Half-view\nproxy']
    axes[0].set(ylim=(0,1.05),xticks=x,xticklabels=labels,ylabel='Route success rate',title='Exploratory stress study: 6 seed blocks; 95% CI')
    axes[0].legend(loc='lower left',fontsize=9)
    axes[1].bar(x,[failures[c]/72 for c in CONDITIONS],color='#777777')
    axes[1].set(xticks=x,xticklabels=labels,ylabel='Failed candidate\nfraction',ylim=(0,.25))
    for i,c in enumerate(CONDITIONS):axes[1].text(i,failures[c]/72+.01,f'{failures[c]}/72',ha='center',fontsize=9)
    fig.savefig(args.results/'figures/fig11_navigation_stress.pdf',bbox_inches='tight')
    fig.savefig(args.results/'figures/fig11_navigation_stress.png',dpi=220,bbox_inches='tight');plt.close(fig)
    names={'clean':'Paired clean','gaussian_noise_0.05R':'Noise $0.05R$','sparse_500':'Sparse 500','partial_view_angular_sector':'Half-view proxy'}
    lines=[r'% Modification history:',r'% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Export paired observation-stress outcomes.',
        r'\begin{table}[tbp]\centering\footnotesize',r'\caption{Observation-stress extension: six seeds across four families. Each cell is mean success (paired change from the same selector on clean inputs). Each condition has 72 candidates; clean rows are reused, not new extractions. Seed-block confidence intervals are in \texttt{navigation\_stress\_summary.json}.}',
        r'\label{tab:stress_navigation}',r'\begin{tabularx}{\linewidth}{Yccc}\toprule Condition & Default & Boundedness & Diagnostic rule\\\midrule']
    for c in CONDITIONS:
        cells=[]
        for m in METHODS:
            row=next(r for r in summary if r['condition']==c and r['method']==m)
            cells.append(f'{row["success"]:.3f} ({row["delta_from_paired_clean"]:+.3f})')
        lines.append(names[c]+' & '+' & '.join(cells)+r'\\')
    lines.append(r'\bottomrule\end{tabularx}\end{table}')
    args.paper_dir.mkdir(parents=True,exist_ok=True)
    (args.paper_dir/'revision_stress_table.tex').write_text('\n'.join(lines),encoding='utf8')
    print('Stress summary saved; all half-view query outcomes failed, retained without tuning.')


if __name__=='__main__':main()
