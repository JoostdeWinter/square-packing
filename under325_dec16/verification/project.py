"""Rerun the upstream checker using an installed, pinned Squares Project package."""
import argparse,sys,hashlib,json
from pathlib import Path
from tempfile import TemporaryDirectory
from sqpack.witness import load_witness, exact_verify
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from to_witness import witness

def main():
    if hasattr(sys,'set_int_max_str_digits'):
        sys.set_int_max_str_digits(50000)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',nargs='*',type=int)
    args=parser.parse_args()
    schema=ROOT/'witnesses'/'witness.schema.yaml'
    with TemporaryDirectory() as work:
        for n in (args.n or [127,232,271,304,306,308]):
            src=ROOT/'witnesses'/f'n{n}.yaml'
            receipt=ROOT/'verification'/'receipts'/f'n{n}.json'
            if not src.is_file():
                src=Path(work)/f'n{n}.yaml'
                cert=ROOT/'appendix'/'certificates'/f'{n}.cert'
                src.write_bytes((json.dumps(witness(cert),separators=(',',':'))+'\n').encode())
                receipt=ROOT/'appendix'/'receipts'/f'n{n}.json'
            saved=json.loads(receipt.read_bytes())
            if saved['sha256']!=hashlib.sha256(src.read_bytes()).hexdigest():
                raise ValueError(f'Changed input file at {n}')
            w=load_witness(src,fallback_schema=schema)
            result,report=exact_verify(w,rational_backend='gmp')
            if not report.valid or not result['verification_passed']:
                raise ValueError(report)
            for field in ('side','n','pairs_tested','minimum_best_pair_gap','minimum_containment_clearance'):
                if str(result[field])!=str(saved['result'][field]):
                    raise ValueError(f'Mismatch at {n} for {field}')
            print(n,'verified',result['pairs_tested'],'pairs',flush=True)

if __name__=='__main__':
    main()
