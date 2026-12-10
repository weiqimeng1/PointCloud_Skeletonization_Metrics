# Modification history:
# 2026-11-23 Qingmeng Wen <wen1@cardiff.ac.uk>: Rebuild normalized grasp figures/tables from external records.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Reproduce matched-method and correspondence-audit figures and tables from saved native records.
# 2026-11-22 Qingmeng Wen <wen1@cardiff.ac.uk>: Assemble manuscript assets from explicit external inputs without versioning generated results.
from pathlib import Path
import argparse,re,shutil,subprocess,sys


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--original',type=Path,required=True,help='Submitted LaTeX source directory with original assets.')
    parser.add_argument('--paper-dir',type=Path,required=True,help='Revised source directory containing main.tex.')
    parser.add_argument('--results',type=Path,required=True,help='External experiment directory with data/ and figures/.')
    parser.add_argument('--latex-support',type=Path,help='Optional external directory with standard xr.sty/plainnat.bst support files.')
    args=parser.parse_args()
    if (args.results/'data/grasp_geometry_raw.json').exists():
        subprocess.run([sys.executable,str(Path(__file__).with_name('report_grasp_geometry.py')),
            '--paper-dir',str(args.paper_dir),'--results',str(args.results)],check=True)
    for data_name,script in [('matched_methods_raw.json','report_matched_methods.py'),
                             ('point_correspondence_audit/status.json','report_correspondence_audit.py')]:
        if (args.results/'data'/data_name).exists():
            subprocess.run([sys.executable,str(Path(__file__).with_name(script)),
                '--paper-dir',str(args.paper_dir),'--results',str(args.results)],check=True)
    text='\n'.join(p.read_text(encoding='utf8') for p in args.paper_dir.glob('*.tex'))
    text=re.sub(r'(?<!\\)%[^\n]*','',text)
    assets=set(re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}',text))
    for relative in sorted(assets):
        target=args.paper_dir/relative
        source=(args.results/'figures'/Path(relative).name if relative.startswith('revision_figures/') else args.original/relative)
        if not source.is_file():raise FileNotFoundError(source)
        target.parent.mkdir(parents=True,exist_ok=True)
        if target.resolve()!=source.resolve():shutil.copy2(source,target)
    for name in ['sn-jnl.cls','sn-mathphys-num.bst']:
        target=args.paper_dir/name;source=args.original/name
        if target.resolve()!=source.resolve():shutil.copy2(source,target)
    support=args.latex_support or args.original
    for name in ['xr.sty','plainnat.bst']:
        source=support/name;target=args.paper_dir/name
        if source.is_file() and target.resolve()!=source.resolve():shutil.copy2(source,target)
    subprocess.run([sys.executable,str(Path(__file__).with_name('export_paper_tables.py')),
        '--out',str(args.paper_dir),'--data-dir',str(args.results/'data')],check=True)
    if (args.results/'data/navigation_stress_raw.json').exists():
        subprocess.run([sys.executable,str(Path(__file__).with_name('report_navigation_stress.py')),
            '--paper-dir',str(args.paper_dir),'--results',str(args.results)],check=True)
    if (args.results/'data/tree_reference_raw.json').exists():
        subprocess.run([sys.executable,str(Path(__file__).with_name('report_tree_reference.py')),
            '--paper-dir',str(args.paper_dir),'--results',str(args.results)],check=True)
    print('Prepared',len(assets),'figure inputs plus class, bibliography style, and generated tables.')


if __name__=='__main__':main()
