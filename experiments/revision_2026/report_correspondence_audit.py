# Modification history:
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Summarize native original-function correspondence audits without assuming individual skeleton samples are independent.
from pathlib import Path
import argparse,json,hashlib
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from report_navigation import BLUE,ORANGE

ROOT=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--results',type=Path,default=ROOT)
    parser.add_argument('--paper-dir',type=Path,default=ROOT.parent/'manuscript_revision');args=parser.parse_args()
    folder=args.results/'data/point_correspondence_audit'
    status=json.loads((folder/'status.json').read_text())
    if not status['finished'] or status['failed_environments'] or status['completed_environments']!=80:raise RuntimeError('Native audit incomplete.')
    rows=[json.loads(p.read_text()) for p in folder.glob('*.json') if p.name!='status.json' and not p.name.endswith('_failure.json')]
    assert len(rows)==80
    summary=[]
    for scene in ['straight','bend','fork','loop']:
        group=[r for r in rows if r['scene']==scene]
        summary.append(dict(scene=scene,n_environments=len(group),**{
            field:dict(mean=float(np.mean([r[field] for r in group])),sd=float(np.std([r[field] for r in group],ddof=1)))
            for field in ['exact_mean','nearest_mean','paired_mean_difference','mean_absolute_difference','exact_valid_fraction','nearest_valid_fraction']}))
    data=dict(summary=summary,overall_exact=float(np.mean([r['exact_mean'] for r in rows])),
        overall_nearest=float(np.mean([r['nearest_mean'] for r in rows])),
        metric_source=status['metric_function'],metric_sha256=hashlib.sha256(Path(status['metric_function']).read_bytes()).hexdigest(),
        matlab=status['matlab_version'],scope='Same original contracted points; only exact input-index provenance versus nearest-original mapping differs. No source function replacement.')
    (args.results/'data/point_correspondence_summary.json').write_text(json.dumps(data,indent=2),encoding='utf8')
    fig,axes=plt.subplots(1,2,figsize=(6.4,2.8),layout='constrained');x=np.arange(4)
    for field,offset,color,label in [('exact_mean',-.15,BLUE,'Exact provenance'),('nearest_mean',.15,ORANGE,'Nearest surface')]:
        axes[0].errorbar(x+offset,[r[field]['mean'] for r in summary],yerr=[r[field]['sd'] for r in summary],fmt='o',color=color,capsize=2,label=label)
    axes[0].set(xticks=x,xticklabels=['Straight','Bend','Fork','Loop'],ylabel='Mean point-centredness',ylim=(-.03,1.03),title='(a) Native point score; mean ± SD')
    axes[0].tick_params(axis='x',labelrotation=25);axes[0].legend(fontsize=8)
    grid=np.linspace(0,1,101)
    for key,color,label in [('exact',BLUE,'Exact provenance'),('nearest',ORANGE,'Nearest surface')]:
        cdf=[]
        for p in folder.glob('*.mat'):
            values=loadmat(p)[key].ravel();values=np.sort(values[np.isfinite(values)])
            cdf.append(np.searchsorted(values,grid,side='right')/len(values))
        axes[1].plot(grid,np.mean(cdf,axis=0),color=color,label=label)
    axes[1].set(xlabel='Point-centredness',ylabel='Mean within-environment ECDF',title='(b) Correspondence sensitivity',ylim=(-.03,1.03))
    axes[1].legend(fontsize=8)
    fig.savefig(args.results/'figures/fig14_correspondence_audit.pdf',bbox_inches='tight')
    fig.savefig(args.results/'figures/fig14_correspondence_audit.png',dpi=220,bbox_inches='tight');plt.close(fig)
    lines=[r'% Modification history:',r'% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Export native correspondence-audit statistics.',
        r'\begin{table}[tbp]\centering\footnotesize',r'\caption{Native original point-centredness function with exact provenance and nearest-surface substitution on the same contracted points. Each family has 20 environments. Values are mean $\pm$ between-environment SD; $\Delta$ is nearest minus exact.}',r'\label{tab:correspondence_audit}',
        r'\begin{tabularx}{\linewidth}{Yccc}\toprule Family & Exact provenance & Nearest surface & Paired $\Delta$\\\midrule']
    for row in summary:
        cells=[row['scene']]
        for field in ['exact_mean','nearest_mean','paired_mean_difference']:
            cells.append('$%.3f\\pm%.3f$'%(row[field]['mean'],row[field]['sd']))
        lines.append(' & '.join(cells)+r'\\')
    lines.append(r'\bottomrule\end{tabularx}\end{table}')
    args.paper_dir.mkdir(parents=True,exist_ok=True)
    (args.paper_dir/'revision_correspondence_table.tex').write_text('\n'.join(lines),encoding='utf8')
    print('Native means: exact',data['overall_exact'],'nearest',data['overall_nearest'])


if __name__=='__main__':main()
