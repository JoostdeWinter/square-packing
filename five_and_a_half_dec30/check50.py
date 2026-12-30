"""Check the first-extra inequality for side 7.45."""
import sys
if not __debug__:raise SystemExit('Enable assertions.')
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import proofcheck as check
from fractions import Fraction as Q
import tempfile,argparse
def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--threads',type=int,default=2)
 parser.add_argument('--compiler',default='g++')
 parser.add_argument('--trap',action='store_true')
 parser.add_argument('--portable',action='store_true')
 parser.add_argument('--plain',action='store_true')
 args=parser.parse_args()
 check.require(1<=args.threads<=128,'Bad thread count')
 p=check.ROOT/'area/A-50-7.45.txt'
 n,L,M,box=check.area_table(p)
 check.require(n==50 and L==Q(149,20) and M<n and L**2>n+Q(11,2),'Wrong table')
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'proof50.exe'
  check.compile_program(exe,'plain' if args.plain else 'area',args.compiler,trap=args.trap,native=not args.portable)
  check.run_area(p,exe,args.threads,args.plain)
 print('PASS 50. s(50) > 7.45.')
if __name__=='__main__':main()
