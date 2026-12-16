"""Offline exact feasibility and comparison against the archived reference sides."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import argparse, csv, json, sys
from cornercheck import check
from to_witness import witness
from verification.projections import verify as project

ROOT = Path(__file__).resolve().parent
MAIN = (127,232,271,304,306,308)

def require(ok, message):
    if not ok:
        raise ValueError(message)

def read(path):
    return json.loads(path.read_bytes())

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def display(side):
    q = -((-side.numerator*10**15)//side.denominator)
    return f"{q//10**15}.{q%10**15:015d}"

def run(n, record, row=None, double=False):
    primary = n in MAIN
    folder = ROOT if primary else ROOT/'appendix'
    cert = folder/'certificates'/f'{n}.cert'
    expected = n*(n-1)//2
    # Geometry checks deliberately precede metadata and digest checks.
    m,side,pairs,_ = check(cert)
    L = F(str(side))
    require(n == m == record['n'] and expected == pairs == record['pairs'], 'Count mismatch')
    require(4*n == record['walls'], 'Wall count mismatch')
    if double or primary:
        require(project(cert,verbose=False) == (n,L,pairs), 'Projection check disagrees')
    require(str(L) == record['new_side'] and digest(cert)==record['certificate_sha256'], 'Certificate mismatch')
    old = F(record['prior_side'])
    contracted = F(record['first_contact'])
    require(0 < L < contracted <= old, 'No strict gain over the reference')
    require(L < F(record['prior_registered_fraction']), 'Reference fraction mismatch')
    encoded = (json.dumps(witness(cert),separators=(',',':'))+'\n').encode('ascii')
    wsha = sha256(encoded).hexdigest()
    receipts = ROOT/'verification'/'receipts' if primary else folder/'receipts'
    receipt = read(receipts/f'n{n}.json')
    result = receipt['result']
    require(receipt['valid'] is True and result['verification_passed'] is True and
            receipt['file']==f'n{n}.yaml' and result['n']==n and result['pairs_tested']==pairs and
            result['side']==str(L) and receipt['sha256']==record['witness_sha256']==wsha,
            'Project receipt mismatch')
    if primary:
        require((ROOT/'witnesses'/f'n{n}.yaml').read_bytes()==encoded,'Witness mismatch')
        require(display(L)==row['upper_bound_rounded_up_15dp'] and
                row['previous_fraction']==str(old) and row['new_fraction']==str(L) and
                row['prior_first_contact_fraction']==str(contracted) and
                row['certificate_sha256']==digest(cert) and int(row['pairs'])==pairs and
                int(row['walls'])==4*n,'Records table mismatch')
        require(F(display(L)) < contracted,'Rounding removes the gain')
    print(f"{n:3d}  PASS  {pairs:5d} pairs  {4*n:4d} walls  " +
          (f"side <= {display(L)}" if primary else "finite-witness refinement"), flush=True)
    return pairs,4*n

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',nargs='*',type=int,help='counts to check, default is the six main results')
    parser.add_argument('--appendix',action='store_true',help='also check every finite-witness refinement')
    parser.add_argument('--double',action='store_true',help='also run full projections on the appendix')
    args=parser.parse_args()
    with (ROOT/'records.csv').open(encoding='utf-8') as stream:
        table={int(r['n']):r for r in csv.DictReader(stream)}
    primary=read(ROOT/'verification'/'exact.json')
    require(sorted(table)==list(MAIN)==sorted(map(int,primary)), 'Main cases missing')
    selected=list(dict.fromkeys(args.n or MAIN))
    if args.appendix or any(n not in MAIN for n in selected):
        other=read(ROOT/'appendix'/'exact.json')
        require(len(other)==117 and not (set(primary)&set(other)), 'Appendix mismatch')
        primary.update(other)
        if args.appendix:
            selected += sorted(int(n) for n in other if int(n) not in selected)
    if any(str(n) not in primary for n in selected):
        parser.error('No such certificate in this release')
    pairs=walls=0
    for n in selected:
        a,b=run(n,primary[str(n)],table.get(n),args.double)
        pairs+=a
        walls+=b
    k=sum(n in MAIN for n in selected)
    print(f"Verified {k} main results and {len(selected)-k} appendix entries. {pairs:,} pairs and {walls:,} walls.")
if __name__=='__main__':
    main()
