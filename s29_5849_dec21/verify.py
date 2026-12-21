#!/usr/bin/env python3
"""Exhaustive integer verification of s(29) > 5849/1000."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from cover import L, U, demand, marks, check_geometry, wall_test, census, check_expansion
from example import example

GRID = [0,10,20,30,40,51,63,75,88,101,116,132,148,
        166,185,204,225,247,270,293,318,343,370,397,424,452,
        481,510,539,568,597,626,655,683,711,738,765,791,815,
        839,862,885,906,927,947,966,986,1005,1024]
LIMIT = 301

def build(source, target, sanitizer=False, all_rays=False):
    flags = ['-std=c++17','-Wall','-Wextra','-O3']
    if all_rays:
        flags.append('-DALL_RAYS')
    if sanitizer:
        flags += ['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
    elif sys.platform.startswith("linux") and os.uname().machine in ("x86_64", "amd64"):
        flags.append("-march=native")
    subprocess.run([os.environ.get('CXX','c++'),*flags,source,'-o',target],check=True)

def input_text(triples, limit):
    rows = [*marks(),(len(GRID)-1,*GRID),(limit,len(triples)),*triples]
    return ''.join(' '.join(map(str,row))+'\n' for row in rows)

def evaluate(exe, triples, limit=LIMIT, control=False):
    command = [exe, '--feasible-control'] if control else [exe]
    demand(all(len(t)==(4 if control else 3) for t in triples), "omission count")
    p = subprocess.run(command, input=input_text(triples,limit), text=True, check=True,
                       stdout=subprocess.PIPE)
    lines = p.stdout.splitlines()
    demand(len(lines)==len(triples), "missing or extra result")
    out = []
    for t, line in zip(triples,lines):
        fields = line.split()
        demand(len(fields)==6 and tuple(map(int,fields[:3]))==t[:3], "unexpected triple")
        status = fields[3]
        n,d = map(int,fields[4:])
        demand(status in ('OPEN','EMPTY') and 1<=n<=limit and 0<=d<=60, "bad record")
        out.append((t,status,n,d))
    return out

def verify_rows(rows, targets):
    rows = sorted(rows)
    demand([t for t,_,_,_ in rows]==targets, "missing or duplicate cases")
    for t,status,n,d in rows:
        demand(status=='EMPTY', f"inconclusive case {t}")
        demand(n%2==1 and 2*d+1<=n, "invalid completed tree")
    check_expansion([t for t,_,_,_ in rows])
    return ''.join(f"{a} {b} {c} {s} {n} {d}\n" for (a,b,c),s,n,d in rows)

def rejection(test):
    try:
        test()
    except ValueError:
        return
    raise RuntimeError("negative control accepted")

def controls(exe, cases):
    # At t=tan(pi/8) the perturbed wall test fails. Removing a full orbit
    # must leave an uncovered triple. A one-node budget must not imply EMPTY.
    rejection(lambda: wall_test(990000,970000,970000))
    rejection(lambda: check_expansion(cases[1:]))
    hard = (11,14,20)
    trial = evaluate(exe,[hard],1)
    demand(trial==[(hard,'OPEN',1,0)], "budget control")
    rejection(lambda: verify_rows(trial,[hard]))
    # A 45-degree square with center (0.499999,0) misses the first layout.
    demand(all(2*(abs(x-499999)+abs(y))**2>U**2 for x,y in marks()),
           "one-layout counterexample")
    demand(any(2*(abs(y-499999)+abs(x))**2<U**2 for x,y in marks()),
           "transpose control")
    # The exact positive control uses the same binary and geometry.
    # In control mode the checker requires a fourth unused label and
    # cannot emit EMPTY, even for an impossible input.
    omitted = tuple(example())
    result = evaluate(exe,[omitted],21,control=True)
    demand(result[0][1]=='OPEN' and result[0][2]>1, "feasible control eliminated")
    print("Controls passed. Exact feasible 28-tile example preserved. Budget and coverage tests passed.",flush=True)

def run(args):
    start = time.monotonic()
    demand(L==5849000 and U==1000000, "board scale")
    edge,diagonal,cert = check_geometry()
    cases = census()
    check_expansion(cases)
    print("Marker inequalities passed.",sum(map(len,cert)),"wall intervals.",
          len(cases),"representatives.",flush=True)
    if args.all_rays:
        print("Full ray lists enabled.")
    with tempfile.TemporaryDirectory() as path:
        work = Path(path)
        exe = work/'exclude'
        build(ROOT/'exclude.cpp',exe,args.sanitize,args.all_rays)
        built = time.monotonic()
        controls(exe,cases)
        if args.controls_only:
            print("Control run only. The 1,255 cases have not been verified.")
            return
        ready = time.monotonic()
        # The last few cases have larger trees. Distribute them round-robin.
        chunks = [cases[j::args.jobs] for j in range(args.jobs)]
        rows = []
        with ThreadPoolExecutor(args.jobs) as pool:
            jobs = [pool.submit(evaluate,exe,chunk) for chunk in chunks]
            for f in as_completed(jobs):
                part = f.result()
                for t,status,_,_ in part:
                    demand(status=='EMPTY', f"inconclusive case {t}")
                rows += part
                print(len(rows),"cases excluded",flush=True)
        ledger = verify_rows(rows,cases).encode('ascii')
        if args.out:
            with args.out.open('xb') as f:
                f.write(ledger)
        print("Fresh ledger SHA-256",sha256(ledger).hexdigest())
        if args.compare:
            demand(ledger==(ROOT/'expected.txt').read_bytes(), "ledger mismatch")
            print("Exact ledger match.")
        n = sum(q[2] for q in rows)
        print(f"Setup and compilation {built-start:.2f} s. Controls {ready-built:.2f} s. "
              f"Full replay and coverage {time.monotonic()-ready:.2f} s. Workers {args.jobs}.")
        print("PASS.",len(rows),"EMPTY representatives covering 4960 triples.",
              n,"nodes. Maximum depth",max(q[3] for q in rows))
        print("s(29) > 5849/1000. Elapsed seconds",round(time.monotonic()-start,2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    count=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)
    p.add_argument('--jobs',type=int,default=min(5,count),choices=range(1,33),
                   help="number of workers, defaults to at most five")
    p.add_argument('--all-rays',action='store_true',help="disable the redundant-ray shortcut")
    p.add_argument('--out',type=Path,help="write a new sorted ledger")
    p.add_argument('--compare',action='store_true',help="compare only after full proof replay")
    p.add_argument('--controls-only',action='store_true')
    p.add_argument('--sanitize',action='store_true')
    run(p.parse_args())
