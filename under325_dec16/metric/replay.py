"""Recompute recorded per-puzzle sides from the pinned Kaggle scorer.
Usage: python3 metric/replay.py [local-scorer.ipynb]
With no argument, downloads the public notebook. No geometry is uploaded.
"""
import csv, hashlib, io, json, sys, tempfile, urllib.request, subprocess
from decimal import Decimal as D
from pathlib import Path
HERE=Path(__file__).resolve().parent
SOURCE="https://www.kaggle.com/kernels/scriptcontent/362888901/download"
SHA="d269f24b02d5f33fbd2149f76b83414b3b446be4d02776560e04631af3365ccf"

def main():
    if len(sys.argv)>1:
        raw=Path(sys.argv[1]).read_bytes()
    else:
        with urllib.request.urlopen(SOURCE,timeout=60) as stream:
            raw=stream.read()
    code="\n".join("".join(c["source"]) for c in json.loads(raw)["cells"] if c["cell_type"]=="code")
    if hashlib.sha256(code.encode()).hexdigest()!=SHA:
        raise ValueError("The notebook code differs from the pinned version.")
    with (HERE.parent/"records.csv").open(encoding='utf-8') as f:
        rows = {int(r['n']):r for r in csv.DictReader(f)}
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)
        (p/"metric.py").write_bytes(code.encode())
        (p/"check_metric.py").write_bytes((HERE/"check_metric.py").read_bytes())
        for name in ("exact-decimals","float-safe"):
            modes=["decimal"] if name=="exact-decimals" else ["decimal","pandas"]
            args=[sys.executable,"check_metric.py",str(HERE/(name+".csv")),str(HERE/"target.csv")]
            if len(modes)>1:
                args.append("--roundtrip")
            run=subprocess.run(args,cwd=d,stdout=subprocess.PIPE,text=True)
            print(name,run.stdout,sep="\n",end="",flush=True)
            run.check_returncode()
            results={(int(r["n"]),r["read_mode"]):r for r in csv.DictReader(io.StringIO(run.stdout))}
            if set(results)!={(n,m) for n in rows for m in modes}:
                raise ValueError("Incomplete score output.")
            with (HERE/(name+"-results.csv")).open() as f:
                saved={(int(r['n']),r['read_mode']):r for r in csv.DictReader(f)}
            for key,r in results.items():
                row=rows[key[0]]
                if r["result"]!="ok" or r["target"]!=row["kaggle_snapshot"]:
                    raise ValueError(r)
                if D(r["side_50dp"])!=D(saved[key]["side_50dp"]):
                    raise ValueError(f"Score differs at {key}. Check parser and dependency versions.")
    print("All intended decimal and float-safe imports reproduced.")
if __name__=="__main__":
    main()
