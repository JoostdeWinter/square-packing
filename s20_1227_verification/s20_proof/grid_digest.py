"""Recreate all integer rows and compare with the original proof's row digest."""
from pathlib import Path
import sys
if not __debug__:raise SystemExit('enable Python assertions')
if len(sys.argv)>2:raise SystemExit('usage: python3 -B grid_digest.py [directory of extracted proof]')
if len(sys.argv)>1:sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from finish import root,cert,hashlib,load,profile,selections,system,check_one,json

def main():
    total=used=proofs=0
    fp=hashlib.sha256()
    for events in load(root/'results/decisions.json').values():
        for e in events:
            if e[0]!='grid':continue
            _,name,h,v,n=e
            vv,data=profile(None,root/'enclosures'/h,False)
            assert list(vv)==v
            choices=list(selections(vv))
            certs=load(cert/(name+'.json'))
            for i in sorted(map(int,certs)):
                rows=system(choices[i],vv,data)
                check_one(rows,certs[str(i)],7*len(choices[i]))
                fp.update(json.dumps([name,i,rows],sort_keys=True,separators=(',',':')).encode())
                total+=len(rows)
                used+=len(certs[str(i)])
                proofs+=1
    assert (proofs,total,used)==(290,76814,4410)
    assert fp.hexdigest()=='1c786f5ef2c2de9b161b5c92ead2f8df56bcaa9d04d3967ca4a3b30526dd3ec2'
    print('PASS',proofs,'certificates,',total,'rows,',used,'used, SHA-256',fp.hexdigest())
if __name__=='__main__':main()
