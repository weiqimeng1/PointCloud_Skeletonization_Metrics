# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Summarize supplied reference-branch diagnostics per tree without treating queries as independent trials.
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from report_navigation import BLUE,ORANGE

ROOT=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--results',type=Path,default=ROOT)
    parser.add_argument('--paper-dir',type=Path,default=ROOT.parent/'manuscript_revision');args=parser.parse_args()
    raw=json.loads((args.results/'data/tree_reference_raw.json').read_text())
    files=sorted({r['file'] for r in raw});summary=[]
    fields=['h0_db','h0_w1','enclosure','enclosure_fraction','centredness','centredness_fraction','valid_fraction','regularity','thin_slab_centredness','thin_slab_valid_fraction']
    for file in files:
        for n in [4096,16384]:
            rows=[r for r in raw if r['file']==file and r['surface_points']==n]
            record=dict(file=file,surface_points=n,n_trials=len(rows))
            for field in fields:
                values=[r[field] for r in rows if r[field] is not None]
                record[field]=dict(mean=float(np.mean(values)) if values else None,
                    sd=float(np.std(values,ddof=1)) if len(values)>1 else None,n_valid_trials=len(values))
            summary.append(record)
    (args.results/'data/tree_reference_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    fig,axes=plt.subplots(2,2,figsize=(6.3,5.5),layout='constrained');x=np.arange(len(files))
    for ax,field,title in zip(axes.flat,['enclosure','centredness','valid_fraction','thin_slab_valid_fraction'],
        ['Boundedness','Conditional centredness','Valid fraction; slab $0.02D$','Valid fraction; slab $0.005D$']):
        for n,offset,color in [(4096,-.08,BLUE),(16384,.08,ORANGE)]:
            rows=[next(r for r in summary if r['file']==f and r['surface_points']==n) for f in files]
            ax.errorbar(x+offset,[r[field]['mean'] for r in rows],yerr=[r[field]['sd'] for r in rows],
                fmt='o',color=color,capsize=2,label=f'{n:,} points')
        ax.set(xticks=x,xticklabels=[f.split('_')[1].split('.')[0] for f in files],xlabel='Apple file identifier',title=title,ylim=(0,1.05))
        ax.grid(alpha=.15)
    axes[0,0].legend(fontsize=9,loc='lower left')
    fig.savefig(args.results/'figures/fig12_tree_reference.pdf',bbox_inches='tight')
    fig.savefig(args.results/'figures/fig12_tree_reference.png',bbox_inches='tight',dpi=220);plt.close(fig)
    lines=[r'% Modification history:',r'% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Export reference-branch scores from repeated observation subsamples.',
        r'\begin{table}[tbp]\centering\footnotesize',r'\caption{Supplied reference branches from five public apple trees. Cells are mean $\pm$ SD over 20 observation subsamples per tree. The geometric reference is fixed; centredness is conditional on valid queries with primary slab $0.02D$.}',r'\label{tab:tree_reference}',
        r'\begin{tabularx}{\linewidth}{Ycccc}\toprule File & Points & Boundedness & Centredness & Valid fraction\\\midrule']
    for row in summary:
        cells=[row['file'].replace('_',r'\_').replace('.npz',''),str(row['surface_points'])]
        for field in ['enclosure','centredness','valid_fraction']:
            cells.append('$%.3f\\pm%.3f$'%(row[field]['mean'],row[field]['sd']))
        lines.append(' & '.join(cells)+r'\\')
    lines.append(r'\bottomrule\end{tabularx}\end{table}')
    args.paper_dir.mkdir(parents=True,exist_ok=True)
    (args.paper_dir/'revision_tree_table.tex').write_text('\n'.join(lines),encoding='utf8')
    print('Reference table and figure exported:',len(summary),'tree/density conditions.')


if __name__=='__main__':main()
