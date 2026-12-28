from pathlib import Path
import struct
import sys
def split(name,pivot,k):
 lab=[j for j in range(45)if not 0x802080200>>j&1]
 data=Path(name+'.remain').read_bytes()
 p=0;z=[bytearray(),bytearray()]
 while p<len(data):
  j,b,n,l=struct.unpack_from('<iiii',data,p)
  q=p+16+8*n
  for s,a in enumerate(z):
   if l!=lab[pivot] or (b>=k)==s:a.extend(data[p:q])
  p=q
 return z
if __name__=='__main__':
 for n,a in enumerate(sys.argv[2:]):
  i,k=map(int,a.split(','))
  for j,part in enumerate(split(sys.argv[1],i,k)):Path(f'in{2*n+j+1:02d}.remain').write_bytes(part)
