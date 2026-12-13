"""One-command rebuild. Add --extract only when original project files are available."""
from pathlib import Path
import argparse, subprocess,sys
HERE=Path(__file__).resolve().parent
def run(file,*args):
    subprocess.run([sys.executable,'-B',str(HERE/file),*args],cwd=HERE,check=True)
if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O or PYTHONOPTIMIZE. The benchmark requires validation checks.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extract',nargs='?',type=Path,const=HERE.parent,metavar='PROJECT_ROOT',
                        help='Rebuild portable inputs from the original project (defaults to parent directory).')
    parser.add_argument('--tables-only',action='store_true',help='Recompute and verify all source tables, without rendering PDFs.')
    args=parser.parse_args()
    if args.extract:
        root=str(args.extract.resolve())
        run('prepare.py',root)
        run('rank_check.py','--extract',root)
    else:
        run('rank_check.py')
    run('analyse.py')
    if not args.tables_only:
        for f in ['plot.py','plot_rank.py']:run(f)
    run('verify.py',*(['--tables-only'] if args.tables_only else []))
