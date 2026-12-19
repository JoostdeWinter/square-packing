"""Show the improvement from folding the center before normalizing the tilt."""
import argparse, os, re, subprocess, tempfile
from verify import ROOT, area, Q, M, G, ceil, require, read_log, charge, one
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit', action='store_true', help='check the stored receipt only')
    parser.add_argument('--jobs', type=int, default=4, choices=range(1,65), metavar='1..64')
    parser.add_argument('--native', action='store_true')
    opt=parser.parse_args()
    folder=ROOT/'example'
    n,L,total,rows=area.grid((folder/'field').read_bytes())
    require(n==431 and L==Q('20.9076'),'wrong example')
    levels=(folder/'levels').read_text().strip()
    require(re.fullmatch('[1-8]{84}',levels),'bad depth settings')
    records=read_log((folder/'log0').read_text(),1,0,3)
    after,bins,leaves=charge(records)
    peak={}
    for _,losses in records.values():
        for cell,d in losses.items():
            peak[cell]=max(peak.get(cell,0),d)
    before=8*sum(peak.values())
    require(Q(after,M)<n-total<=Q(before,M),'example does not distinguish the two estimates')
    print(f'{bins} charged cells, {leaves} leaves, available mass {float(n-total):.12f}')
    for method,loss in [('Eight maps',before),('Four reflections and optional transpose',after)]:
        print(method,loss,'mass ticks, margin',float(n-total-Q(loss,M)))
    if opt.audit:
        print('Receipt only. Geometry was not replayed.')
        return
    body=f'0 {ceil(G*L/2)} {levels}\n'+area.geometry(rows)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/('cover.exe' if os.name=='nt' else 'cover')
        flags=['-std=c++17','-O3','-UNDEBUG']
        if opt.native: flags+=['-march=native']
        if os.name=='nt': flags+=['-Wl,--stack,67108864']
        subprocess.run([os.environ.get('CXX','g++'),*flags,str(ROOT/'src/cover.cpp'),'-o',str(exe)],check=True)
        one((n,L,total,3,body),exe,opt.jobs)
if __name__=='__main__':main()
