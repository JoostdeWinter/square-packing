from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'uuu'))
from supplement import *
key='joint8005100_40020440_-1_01111011'
ids=[0, 1, 2, 6, 7, 13, 19, 5, 39, 23, 44, 43, 42, 41, 40, 38, 37, 36, 35, 31, 30, 29, 28, 25, 24, 18, 33, 34, 32, 26, 21, 20, 22, 15, 16, 9, 11, 4, 17, 10, 3]
def run():
 g=read20(D,'left1',7,ids)
 A=json.loads((HERE/'bounds.json').read_text())
 for i,z in g.items():
  b=list(map(Q,A[str(i)]))
  for j in (0,2):
   z[j]=max(z[j],HALF-H)
   z[j+1]=min(z[j+1],H-HALF)
  for j in (0,2,4):verify(b[j]<=z[j]<=z[j+1]<=b[j+1],str((i,j,b[j:j+2],z[j:j+2])))
 print('PASS additional UUU region',key)
if __name__=='__main__':run()
