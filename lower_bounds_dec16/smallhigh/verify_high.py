"""Offline geometry replay for square-count exclusions in the 101..324 range."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
import csv, hashlib, json, os, subprocess, sys, tempfile
from pathlib import Path
if not __debug__: raise RuntimeError("Run with assertions enabled.")
ROOT=Path(__file__).resolve().parent
BASE=Path(os.environ.get("DW1246_ROOT",str(ROOT/"upstream"))).resolve()
sys.path.insert(0,str(BASE))
import extension,gridverify,geometry,replay
from functools import lru_cache
from math import ceil, floor
G=2**30
AQ=10**7
assert G==geometry.G and AQ==geometry.AQ
assert (2*83+1+400)**2>=2*400**2 and 2*707107**2>10**12
@lru_cache(maxsize=256)
def angle_template(j,k):
    """Same trisection and exact half-extents as #1246, cached across cases."""
    assert 0<=j<84 and 1<=k<=8
    bins=[(j,200,0)]
    rows=[]
    for a,b,d in bins:
        first=len(bins)
        if d<k:
            for r in (3*a-1,3*a,3*a+1):
                if r>=0 and (2*r-1+6*b)**2<2*(6*b)**2:
                    bins.append((r,3*b,d+1))
            assert len(bins)>first
        q=2*b; p=max(0,2*a-1)
        low=G*(q*q+2*p*q-p*p),2*(q*q+p*p)
        p=2*a+1
        high=ceil(F(707107*G,10**6)) if (q+p)**2>=2*q*q else ceil(F(G*(q*q+2*p*q-p*p),2*(q*q+p*p)))
        assert b*b+a*a<=10**13
        rows.append((f'{b*b-a*a} {2*a*b} {b*b+a*a} {G//2} 0 ',*low,high,
                     f' {(AQ+b-1)//b} {first} {len(bins)-first}\n'))
    return rows

def write_strip_tree(j,k,frame,delta,e,path):
    assert e in ('x','y') and delta>0
    shift=G*delta/2
    sn,sd=shift.numerator,shift.denominator
    mid=ceil(G*frame/2)
    rows=angle_template(j,k)
    out=[str(len(rows))+'\n']
    for start,num,den,hi,end in rows:
        low=(num*sd-sn*den)//(den*sd)
        lim=min(mid,hi)
        x,y=(lim,mid) if e=='x' else (mid,lim)
        assert 0<=low<=lim
        out.append(f'{start}{low} {low} {x} {y}{end}')
    path.write_text(''.join(out))

UNIT=10**8
TABLE={int(r["n"]):r for r in csv.DictReader((BASE/"results.csv").open())}
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def validate(n,kind,tag=None):
    tag=str(n) if tag is None else tag
    assert tag==str(n) or (kind=="grid" and tag==str(n)+"-new")
    assert 101<=n<325 and n==int(TABLE[n]["source_n"])
    name=TABLE[n]["certificate"]
    assert name.startswith("G")
    older=F(TABLE[n]["side"])
    strip=kind=="strip"
    path=ROOT/("receipts" if strip else "newgrids")/f"{tag}.json"
    record=json.loads(path.read_text())
    assert record["n"]==n and record["source"]==name and F(record["old"])==older
    new=F(record["new"])
    assert older<new and new-older==F(record["gain"]) and (new*UNIT).denominator==1
    witness=BASE/"grids"/(name+".txt")
    assert digest(witness)==record["source_sha256"]
    if not strip:
        witness=ROOT/"newgrids"/f"{tag}.txt"
        assert digest(witness)==record["grid_sha256"]
    count,frame,total,rows=gridverify.load(witness)
    assert count==n and 0<total<n and F(record["mass"])==total
    assert frame==(older if strip else new)
    expect={(e,j) for e in (("x","y") if strip else ("full",)) for j in range(84)}
    for e,j,u,k,nodes,leaves,least in record["bins"]:
        expect.remove((e,j))
        assert all(type(z)==int for z in (j,u,k,nodes,leaves,least))
        assert 1<=k<=8 and nodes>=leaves>0 and least>=geometry.M
        if strip: assert new<=older+F(u,UNIT)<older+F(1,2)
        else: assert u==0
    assert not expect
    return record,new,frame,rows

def strips(binary,workers,frame,rows,record,match):
    # A bin may have succeeded at a larger side before a later bin forced a decrease.
    # Its centre domain contains that bin's domain at the reported side.
    if Path(binary).name in ('batch','packed'):
        import batch
        return batch.strips(binary,workers,frame,frame,rows,record["bins"],match,crop=True)
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        # Discard nonnegative terms far from the active edge. Total mass still
        # counts the full grid. Each strip tile has extent at most sqrt(2).
        for i,e in enumerate(("x","y")):
            geometry.write_grid(work/("grid_"+e),[(r,m) for r,m in rows if 2*r[i]<=3])
        def run(item):
            e,j,u,k,*rest=item
            tree=work/f"{e}_{j}"
            grid=work/("grid_"+e)
            for depth in range(k,9):
                write_strip_tree(j,depth,frame,F(u,UNIT),e,tree)
                r=subprocess.run([binary,grid,tree,"30000000","strip"],capture_output=True,text=True)
                t=r.stdout.split()
                if r.returncode==1 and t and t[0]=="UNDECIDED": continue
                assert r.returncode==0 and len(t)==7 and t[0]=="PASS",(item,r.stdout,r.stderr)
                nodes,leaves,clips,level,least,changes=map(int,t[1:])
                assert nodes>=leaves>0 and least>=geometry.M
                if match: assert [e,j,u,depth,nodes,leaves,least]==item
                return e,j,depth,nodes,leaves,least
            raise RuntimeError(("unresolved strip",item))
        with ThreadPoolExecutor(workers) as pool:
            result=list(pool.map(run,record["bins"]))
        assert len(result)==168
        return result

def verify(n,kind,binary,workers=1,whole=False,match=False,tag=None):
    rec,new,frame,rows=validate(n,kind,tag)
    if binary is None:
        print("AUDIT",n,kind,"side",rec["new"],flush=True)
        return new
    if kind=="strip" and not whole:
        rc=strips(binary,workers,frame,rows,rec,match)
    else:
        if kind=="strip":
            # Use just the old grid as a density. Recheck all admissible poses.
            box=extension.domain(frame,frame,new,"full")
            hints=None
        else:
            def box(low,p,q):
                from math import floor,ceil
                top=ceil(geometry.G*new/2)
                return floor(low),floor(low),top,top
            hints={(e,j):k for e,j,u,k,*_ in rec["bins"]}
        rc=replay.directions(binary,workers,rows,[("full",box)],hints)
        if match and kind=="grid":
            assert sorted([e,j,0,k,a,b,c] for e,j,k,a,b,c in rc)==sorted(rec["bins"])
    print("PASS",n,kind,"side",rec["new"],"bins",len(rc),"nodes",sum(r[3] for r in rc),"least",min(r[5] for r in rc),flush=True)
    return new

def build(work,sanitize):
    source=os.environ.get("DW1246_FAST_SOURCE")
    if not source: return replay.build(work,sanitize=sanitize)
    checker=work/"checker"
    cmd=[os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off"]
    if sanitize: cmd+=["-fsanitize=undefined","-fno-sanitize-recover=all"]
    subprocess.run([*cmd,Path(source).resolve(),"-o",checker],check=True)
    return checker

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--case",nargs="+",type=int)
    p.add_argument("--source",choices=["best","strip","grid","all"],default="best")
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--whole",action="store_true",help="Recheck the entire centre domain, including the #1246 premises")
    p.add_argument("--match",action="store_true",help="Require identical original statistics for matching domains")
    p.add_argument("--audit",action="store_true",help="Check metadata and exact masses only")
    p.add_argument("--sanitize",action="store_true")
    args=p.parse_args()
    assert args.workers>0
    def cases(kind):
        return {int(f.stem) for f in (ROOT/("receipts" if kind=="strip" else "newgrids")).glob("*.json") if f.stem.isdigit()}
    cs,cg=cases("strip"),cases("grid")
    avail=cs if args.source=="strip" else cg if args.source=="grid" else cs|cg
    counts=args.case or sorted(avail)
    assert counts
    with tempfile.TemporaryDirectory() as d:
        binary=None if args.audit else build(Path(d),args.sanitize)
        checked={}
        for count in counts:
            n=int(TABLE[count]["source_n"])
            assert n==count or (n,count)==(111,112)
            assert n in avail,(n,args.source,"missing certificate")
            kinds=(["grid"] if n in cg else ["strip"]) if args.source=="best" else [args.source]
            if args.source=="all": kinds=(["strip"] if n in cs else [])+(["grid"] if n in cg else [])
            for k in kinds:
                if (n,k) not in checked: checked[n,k]=verify(n,k,binary,args.workers,args.whole,args.match)
                if n<count:
                    assert checked[n,k]>F(TABLE[count]["side"])
                    print("DELETION",count,"from",n,k,"side",checked[n,k],flush=True)

if __name__=="__main__": main()
