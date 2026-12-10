# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Report within-scene metric concordance with route success using existing candidates.
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Define route success, paired differences and confidence intervals in Table 4.
# 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Include all prespecified selectors in the main table and plot default diagnostics separately.
# 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Use algorithm names in the published matched figure and table, retaining stored method keys.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Report same-input method comparisons with paired seed-block uncertainty and all predeclared selectors.
from itertools import combinations
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from report_navigation import interval,BLUE,ORANGE

ROOT=Path(__file__).resolve().parent
METHODS=['Original MATLAB','Native L1']
METHOD_LABELS=dict(zip(METHODS,['Laplacian-based','L1-medial']))
RULES=['default','shortest_graph','enclosure','centredness','smoothness','diagnostic_vector']


METRIC_ORDER = {
    'h0_db_common_graph': ('$H_0$ distance', -1),
    'enclosure': ('Boundedness', 1),
    'centredness_weighted': ('Centredness $\\times$ valid fraction', 1),
    'smoothness': ('Smoothness', 1),
}


def pairwise_concordance(raw):
    """Compare usable candidates within an algorithm and held-out environment."""
    rng = np.random.default_rng(20261210)
    bootstrap = rng.integers(20, size=(10000, 20))
    results = []
    for method in METHODS:
        groups = {
            (scene, seed): [r for r in raw if r['method'] == method and r['scene'] == scene
                            and r['seed'] == seed and not r['extraction_failed']]
            for scene in ('fork', 'loop') for seed in range(20)
        }
        for metric, (_, direction) in METRIC_ORDER.items():
            counts = np.zeros((20, 2), dtype=int)
            for (_, seed), candidates in groups.items():
                values = [
                    r.get(metric) if metric != 'centredness_weighted'
                    else (r['centredness'] * r['valid_fraction'] if r.get('centredness') is not None
                          and r.get('valid_fraction') is not None else None)
                    for r in candidates
                ]
                for a, b in combinations(range(len(candidates)), 2):
                    first, second = values[a], values[b]
                    if first is None or second is None or not np.isfinite([first, second]).all():
                        continue
                    score_delta = direction * (first - second)
                    route_delta = candidates[a]['success_rate'] - candidates[b]['success_rate']
                    if abs(score_delta) <= 1e-12 or abs(route_delta) <= 1e-12:
                        continue
                    counts[seed] += (int(score_delta * route_delta > 0), 1)
            correct, total = counts.sum(axis=0)
            drawn = counts[bootstrap].sum(axis=1)
            valid = drawn[:, 1] > 0
            ci = np.quantile(drawn[valid, 0] / drawn[valid, 1], [.025, .975]).tolist() if total else None
            results.append(dict(method=METHOD_LABELS[method], metric=metric, preferred_direction=direction,
                                concordant_pairs=int(correct), comparable_pairs=int(total),
                                fraction=float(correct / total) if total else None, ci95=ci))
    return results


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--results',type=Path,default=ROOT)
    parser.add_argument('--paper-dir',type=Path,default=ROOT.parent/'manuscript_revision');args=parser.parse_args()
    raw=json.loads((args.results/'data/matched_methods_raw.json').read_text())
    selected=json.loads((args.results/'data/matched_methods_selections.json').read_text())
    previous=json.loads((args.results/'data/navigation_summary.json').read_text())['summary']
    rng=np.random.default_rng(20261122);summary=[]
    for method in METHODS:
        baseline={(r['scene'],r['seed']):r['success'] for r in selected if r['method']==method and r['rule']=='default'}
        for rule in RULES:
            rows=[r for r in selected if r['method']==method and r['rule']==rule and r['split']=='test']
            blocks=np.array([np.mean([r['success'] for r in rows if r['seed']==seed]) for seed in range(20)])
            delta=np.array([np.mean([r['success']-baseline[(r['scene'],seed)] for r in rows if r['seed']==seed]) for seed in range(20)])
            row=dict(method=method,rule=rule,environments=len(rows),seed_blocks=20,success=float(blocks.mean()),
                success_ci95=interval(blocks,rng),delta=float(delta.mean()),delta_ci95=interval(delta,rng))
            if method=='Native L1':
                old=next(r for r in previous if r['scene']=='held_out' and r['method']==rule)
                assert np.isclose(old['success'],row['success']) and np.isclose(old['paired_delta'],row['delta'])
                row['success_ci95']=old['success_ci95'];row['delta_ci95']=old['delta_ci95']
            summary.append(row)
    (args.results/'data/matched_methods_summary.json').write_text(json.dumps(dict(summary=summary,
        bootstrap_replicates=10000,unit='20 shared-seed blocks, two held-out families retained jointly',
        reused_l1_intervals='Existing identical-outcome analysis retained for consistency'),indent=2),encoding='utf8')
    concordance = pairwise_concordance(raw)
    (args.results/'data/navigation_metric_concordance.json').write_text(json.dumps(dict(
        scope='usable candidates paired within the same method, held-out environment and route set',
        exclusions='undefined scores and tied metric values or route outcomes',
        resampling='20 shared-seed blocks jointly over fork and loop; 10000 replicates',
        rows=concordance),indent=2,allow_nan=False),encoding='utf8')
    fig=plt.figure(figsize=(7.5,5.7),layout='constrained')
    grid=fig.add_gridspec(2,4)
    geometry=fig.add_subplot(grid[0,:2])
    persistence=fig.add_subplot(grid[0,2:])
    regularity=fig.add_subplot(grid[1,:2])
    ranking=fig.add_subplot(grid[1,2:])
    defined=[]
    for method,color in zip(METHODS,[BLUE,ORANGE]):
        rows=[r for r in raw if r['method']==method and r['default'] and r['scene'] in ['fork','loop'] and not r['extraction_failed']]
        defined.append(rows)
        good=[r for r in rows if r.get('centredness') is not None]
        short=METHOD_LABELS[method]
        geometry.scatter([r['enclosure'] for r in good],[r['centredness'] for r in good],s=15,color=color,alpha=.65,label=f'{short} (n={len(good)})')
        good=[r for r in rows if r.get('smoothness') is not None]
        regularity.scatter([r['valid_fraction'] for r in good],[r['smoothness'] for r in good],s=15,color=color,alpha=.65)
    geometry.set(xlabel='Mean boundedness',ylabel='Conditional centredness',title='(a) Default graph geometry')
    geometry.legend(fontsize=9,loc='lower left')
    persistence.boxplot([[r['h0_db_common_graph'] for r in rows] for rows in defined],tick_labels=[METHOD_LABELS[m] for m in METHODS],showfliers=True)
    persistence.set(ylabel='$d_B$ (normalized)',title='(b) Common 512-point support')
    regularity.set(xlabel='Centredness valid fraction',ylabel='Directed smoothness',title='(c) Validity and smoothness',xlim=(-.03,1.03),ylim=(-.03,1.03))
    positions=np.arange(len(METRIC_ORDER))
    for method, offset, color in zip(METHODS, (-.12,.12), (BLUE,ORANGE)):
        rows=[r for r in concordance if r['method']==METHOD_LABELS[method]]
        valid=[r['fraction'] is not None for r in rows]
        scores=np.asarray([r['fraction'] for r in rows if r['fraction'] is not None])
        bounds=np.asarray([r['ci95'] for r in rows if r['ci95'] is not None]).T
        if len(scores):
            ranking.errorbar(scores,positions[valid]+offset,xerr=np.maximum(0,[scores-bounds[0],bounds[1]-scores]),
                             fmt='o',color=color,capsize=2)
        for position, row in zip(positions, rows):
            if row['fraction'] is None:
                ranking.text(.04,position+offset,'No ranked pairs',color=color,ha='left',va='center',fontsize=8)
    ranking.axvline(.5,color='.55',linewidth=.8,linestyle='--')
    ranking.set(yticks=positions,yticklabels=['$H_0$ distance','Boundedness','Weighted centredness','Smoothness'],
                xlabel='Agreement with higher route success',title='(d) Within-scene candidate pairs',xlim=(-.01,1.01))
    ranking.set_ylim(len(METRIC_ORDER)-.5,-.5)
    fig.savefig(args.results/'figures/fig13_matched_methods.pdf',bbox_inches='tight')
    fig.savefig(args.results/'figures/fig13_matched_methods.png',dpi=220,bbox_inches='tight');plt.close(fig)
    lines=[r'% Modification history:',r'% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Clarify route success, pairing and confidence intervals.',r'% 2026-11-24 Qingmeng Wen <wen1@cardiff.ac.uk>: Export all six selection rules.',r'% 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Export original-implementation matched selection results.',
        r'\begin{table}[tbp]\centering\footnotesize',r'\caption{Same-input comparison on 40 held-out fork/loop environments. Paired $\Delta$ is the difference in route success rate relative to the default parameter setting of the same algorithm, evaluated on the same route queries in each environment. CI denotes a 95\% confidence interval based on 20 shared-seed blocks. Candidate grids were set separately for each method, and extraction failures remain in the denominator.}',r'\label{tab:matched_methods}',
        r'\begin{tabularx}{\linewidth}{YYcc}\toprule Method & Selector & Route success rate [CI] & Paired $\Delta$ [CI]\\\midrule']
    for method in METHODS:
        for rule,label in [('default','Default'),('shortest_graph','Shortest graph'),
                           ('enclosure','Boundedness'),('centredness',r'Centredness $\times$ valid fraction'),
                           ('smoothness','Smoothness'),('diagnostic_vector','Diagnostic rule')]:
            row=next(r for r in summary if r['method']==method and r['rule']==rule)
            lo,hi=row['success_ci95'];dl,dh=row['delta_ci95']
            lines.append(f'{METHOD_LABELS[method]} & {label} & {row["success"]:.3f} [{lo:.3f}, {hi:.3f}] & {row["delta"]:+.3f} [{dl:+.3f}, {dh:+.3f}]'+r'\\')
    lines.append(r'\bottomrule\end{tabularx}\end{table}')
    args.paper_dir.mkdir(parents=True,exist_ok=True)
    (args.paper_dir/'revision_matched_table.tex').write_text('\n'.join(lines),encoding='utf8')
    print(json.dumps([r for r in summary if r['method']=='Original MATLAB' and r['rule']=='diagnostic_vector']))


if __name__=='__main__':main()
