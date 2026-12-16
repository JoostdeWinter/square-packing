"""Small Windows menu. All proof jobs run in the command-line verification driver."""
import os
from pathlib import Path
import subprocess
import sys
import setup_check

if not __debug__:
    raise SystemExit('Enable assertions.')
ROOT=Path(__file__).resolve().parent

def run(name,*args):
    print('Running',name,*args,flush=True)
    subprocess.run([sys.executable,'-B',ROOT/name,*args],cwd=ROOT,check=True)

def main():
    print('Square packing | 817 lower bounds | Windows review')
    print('Checks read the extracted files and build in a temporary directory.')
    setup_check.integrity()
    setup_check.prepare()
    print('Options 2, 5 and 8 save progress locally. After an interruption they use your own finished checks.')
    print('A successful run clears its progress file. See WINDOWS.md for fresh commands.')
    print("""
  1   Short check for all 817 counts, using three prior results
  2   Step 4 for all 817 counts from scratch, accelerated
  3   One of 16 independent parts of Step 4
  4   Only the 21 exact improvements
  5   All 817 strongest endpoints from scratch, longest run
  6   Setup test only, including the wall checker
  7   One of 32 independent parts of the strongest table
  8   Finish the strongest table after the original Step 4 passed in full
""")
    choice=sys.argv[1] if len(sys.argv)>1 else input('Select 1-8 and press Enter: ').strip()
    if choice=='6':
        setup_check.preflight()
        return
    jobs=str(max(1,min(8,os.cpu_count() or 1)))
    if choice=='8':
        print('Only for a successful, unfiltered original Step 4 run with PASS 174 shared certificates and exit code 0.')
        if input('If this was your run, type YES and press Enter: ').strip().upper()!='YES':
            raise SystemExit('No prior run assumed. For a full independent replay choose 5.')
        old=input('Original extracted folder containing SHA256SUMS: ').strip().strip('"')
        if not old:
            raise SystemExit('An original extraction is required for this option.')
        run('continue_best.py',old,'--standalone-passed','--jobs',jobs,'--resume')
        return
    if choice in ('3','7'):
        table='standalone' if choice=='3' else 'best'
        k=16 if choice=='3' else 32
        common=['--table',table,'--parts',str(k)]
        run('plan.py',*common)
        part=sys.argv[2] if len(sys.argv)>2 else input(f'Choose part 1-{k}: ').strip()
        if part not in [str(i) for i in range(1,k+1)]:
            raise SystemExit('Invalid part.')
        run('plan.py',*common,'--part',part,'--replay','--jobs',jobs)
        return
    if choice=='4':
        run('review.py','exact','--jobs',jobs)
        return
    if choice=='1':
        print('This check uses prior T-403, T-422 and T-395 coverage. The economy table retains the 21 exact results.')
        args=['economy','--compact','--match']
    elif choice=='2':
        print('This checks the same standalone table as step 4. Historical traversal counters may differ.')
        args=['standalone','--fast','--resume']
    elif choice=='5':
        args=['best','--fast','--resume']
    else:
        raise SystemExit('Invalid choice.')
    run('verify.py','--replay',*args,'--jobs',jobs)

if __name__=='__main__':
    try:
        main()
    except subprocess.CalledProcessError as e:
        print('STOP. The requested check did not complete. See the error above and WINDOWS.md.',file=sys.stderr)
        raise SystemExit(1) from e
