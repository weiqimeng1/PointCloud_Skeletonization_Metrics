# Modification history:
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Match published labels to the manuscript metric names.
# 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Export revised diagnostics for the three provenance-checked named objects.
# 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Generate paper tables directly from paired controlled and navigation summaries.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Describe shared-seed bootstrap blocks in navigation table captions.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Accept external result directories to keep generated data outside the source checkout.
from pathlib import Path
import csv,json,math,argparse

ROOT=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,default=ROOT.parent/'manuscript_revision')
    parser.add_argument('--data-dir',type=Path,default=ROOT/'data');args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader((args.data_dir/'controlled_summary.csv').open()))
    cases=[('defect','offset',0,'Clean'),('defect','offset',.5,'Offset $0.5R$'),
           ('defect','excursion',1.5,'Excursion $1.5R$'),('defect','jitter',.1,'Jitter $0.1R$'),
           ('defect','jitter',.2,'Jitter $0.2R$'),('observation','missing_sector',.4,'Missing sector 40\\%'),
           ('observation','missing_sector',.5,'Missing sector 50\\%')]
    content=[r'% Modification history:',r'% 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Export measured means, SD and same-seed changes.',
        r'\begin{table}[t]\centering\footnotesize',r'\caption{Selected repeated controls. Each cell reports mean $\pm$ sample SD and paired mean change $\Delta$ from the same-seed clean case. Twenty trials are retained; conditional centredness has 17 valid trials for the 40\% sector and none for the 50\% sector. Full magnitudes and other diagnostics are shown in the figures and exported records.}',
        r'\label{tab:revision_controlled}',r'\setlength{\tabcolsep}{4pt}',r'\begin{tabularx}{\linewidth}{Yccc}\toprule',
        r'Condition & Conditional centredness & Valid fraction & Directed smoothness\\\midrule']
    for family,condition,level,label in cases:
        row=next(r for r in rows if r['family']==family and r['condition']==condition and float(r['level'])==level)
        cells=[]
        for field in ['centredness_mean','centredness_valid_fraction','smoothness_revised']:
            if not row[field+'_mean']:cells.append('Undefined');continue
            mean,sd,delta=[float(row[field+k]) for k in ['_mean','_sd','_delta_mean']]
            cells.append(r'\makecell{$%.3f\pm%.3f$\\$\Delta%+.3f$}'%(mean,sd,delta))
        content.append(label+' & '+' & '.join(cells)+r'\\[3pt]')
    content.extend([r'\bottomrule\end{tabularx}\end{table}'])
    (args.out/'revision_controlled_table.tex').write_text('\n'.join(content),encoding='utf-8')
    stats=json.loads((args.data_dir/'navigation_summary.json').read_text())['summary']
    names={'default':'Default radius','shortest_graph':'Shortest graph','enclosure':'Boundedness',
           'centredness':'Centredness $\\times$ valid fraction','smoothness':'Smoothness','diagnostic_vector':'Diagnostic rule'}
    content=[r'% Modification history:',r'% 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Export held-out environment bootstrap results.',
        r'\begin{table}[t]\centering\footnotesize',r'\caption{Held-out fork/loop navigation: 40 environments, each with 12 paired queries. Intervals bootstrap 20 seed blocks jointly across families, preserving shared-seed dependence; $\Delta$ is relative to default, with failure retained.}',r'\label{tab:revision_navigation}',
        r'\begin{tabularx}{\linewidth}{Ycc}\toprule Selection & Route success rate [CI] & Paired $\Delta$ [CI]\\\midrule']
    for method,label in names.items():
        row=next(r for r in stats if r['scene']=='held_out' and r['method']==method)
        lo,hi=row['success_ci95'];dl,dh=row['delta_ci95']
        content.append(label+f' & {row["success"]:.3f} [{lo:.3f}, {hi:.3f}] & {row["paired_delta"]:+.3f} [{dl:+.3f}, {dh:+.3f}]'+r'\\')
    content.append(r'\bottomrule\end{tabularx}\end{table}')
    (args.out/'revision_navigation_table.tex').write_text('\n'.join(content),encoding='utf-8')


    objects = args.data_dir/'representative_objects.json'
    if objects.is_file():
        labels = {'horse':'Horse', 'apple_tree':'Apple tree', 'cave':'Cave section'}
        rows = json.loads(objects.read_text(encoding='utf8'))
        lines = [
            '% Modification history:',
            '% 2026-12-10 Qingmeng Wen <wen1@cardiff.ac.uk>: Tabulate measured revised diagnostics.',
            r'\begin{table}[tbp]\centering\footnotesize',
            r'\caption{Revised scores for newly extracted skeletons of the three named repository objects. The $H_0$ distances compare observation and contracted point sets. Boundedness is the fraction meeting the 0.75 threshold; centredness is the mean over valid curve samples.}',
            r'\label{tab:representative_objects}',
            r'\begin{tabularx}{\linewidth}{Yrrrrrr}\toprule',
            r'Object & Points & $d_B$ & $d_{W_1}$ & Boundedness & \makecell{Centredness\\(valid fraction)} & Smoothness\\\midrule',
        ]
        for row in rows:
            if row['name'] in labels:
                lines.append(labels[row['name']] +
                    f" & {row['input_points']:,} & {row['db']:.3f} & {row['w1']:.3f}" +
                    f" & {row['boundedness']:.3f} & {row['centredness']:.3f} ({row['valid_fraction']:.2f})" +
                    f" & {row['regularity']:.3f}"+r'\\')
        lines.append(r'\bottomrule\end{tabularx}\end{table}')
        (args.out/'revision_objects_table.tex').write_text('\n'.join(lines),encoding='utf8')


if __name__=='__main__':main()
