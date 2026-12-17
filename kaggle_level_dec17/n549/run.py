#!/usr/bin/env python3
"""Replay the exact geometry and direct comparison with the bundled SquareMath snapshot.

From the directory containing witnesses/ and references/, a one-time network setup
requires Python 3.11+ and uv. It obtains the hash-checked upstream files and a
local Python 3.14.7 environment. It does not publish or edit anything upstream.

    python3 run.py --prepare
    python3 run.py --out replay

Append counts to process only selected witnesses. For a comparison with the
classical Göbel bound where the package gives no rational reference, use

    python3 run.py --step candidate --out replay 636

For n=636 without a reference the default run selects this comparison automatically.

An existing checkout with its packages installed can use this command.

    /path/to/packing/.venv/bin/python run.py --project /path/to/packing --out replay

Use --step full for the much slower, additional stock Fraction contraction replay.
The ordinary run calls the project contraction tool with --no-routes, which retains
its exact wall and pair checks on both inputs. Separate project verifiers decide
each candidate with exact GMP rationals, and packing-witness checks each reference.
After the ordinary run, --step routes runs the project's two exact checks on
the original reference and its first-contact contraction using GMP. The checks do not
assess priority, attribution, publication, global optimality or new site changes.
"""
from __future__ import annotations

import argparse
import contextlib
from collections import Counter
import math
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from fractions import Fraction

REVISION = "95cef1654a567b5ace2ffef36370c3ec4dba0223"
HERE = Path(__file__).resolve().parent
PROJECT = HERE / "packing"
PYTHON = Path("Scripts/python.exe" if os.name == "nt" else "bin/python")
LOCK_NAMES = ("sqpack", "sympy", "markdown-it-py")


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_source(project):
    for name, pin in FILES.items():
        path = project / name
        need(path.is_file() and digest(path) == pin, f"Missing or modified {name}. Need jlevy/squares at {REVISION}.")


def prepare():
    """Fetch only the required part of the checkout, then install from its lock."""
    import concurrent.futures
    import shutil
    import tempfile
    import tomllib
    import urllib.request

    uv = shutil.which("uv")
    need(uv, "Install uv first, or supply an existing checkout and its Python.")
    def fetch(item):
        name, pin = item
        dst = PROJECT / name
        if not dst.exists():
            url = f"https://raw.githubusercontent.com/jlevy/squares/{REVISION}/packing/{name}"
            for attempt in range(3):
                try:
                    with urllib.request.urlopen(url, timeout=60) as response:
                        data = response.read()
                    break
                except OSError:
                    if attempt == 2:
                        raise
                    time.sleep(2**attempt)
            need(hashlib.sha256(data).hexdigest() == pin, f"SHA-256 mismatch for {name}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("xb") as f:
                f.write(data)
    print(f"Obtaining pinned SquareMath source files from {REVISION}", flush=True)
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, FILES.items()))
    check_source(PROJECT)
    packages = {p["name"]: p for p in tomllib.loads((PROJECT/"uv.lock").read_text())["package"]}
    seen, lines = set(), []
    def add(name):
        if name in seen:
            return
        seen.add(name)
        p = packages[name]
        if name != "sqpack":
            hashes = ["--hash=" + wheel["hash"] for wheel in p["wheels"]]
            lines.append(" ".join([name + "==" + p["version"], *hashes]))
        for req in p.get("dependencies", []):
            add(req["name"])
    for name in LOCK_NAMES:
        add(name)
    venv = HERE / ".venv"
    py = venv / PYTHON
    if not py.exists():
        subprocess.run([uv, "venv", "--python", "3.14.7", str(venv)], check=True)
    cmd = [uv, "pip", "install", "--python", str(py)]
    with tempfile.TemporaryDirectory() as d:
        req = Path(d)/"requirements.txt"
        req.write_text("\n".join(lines)+"\n")
        subprocess.run(cmd + ["--require-hashes", "-r", str(req)], check=True)
    subprocess.run(cmd + ["--no-deps", "-e", str(PROJECT)], check=True)


def save(path, record):
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def claim(n, new, old):
    """Match the two submitted encodings exactly, then exercise project offer rules."""
    from devtools import upper_bound_reports as reports
    from devtools import evand_exact_certificates as cert
    data = reports.parse_certificate(new.read_bytes(), n, "witness-corners")
    need(new.stat().st_size <= reports.MAX_SOURCE_BYTES, "Witness exceeds the project input size limit")
    txt = new.with_suffix(".txt")
    if txt.exists() or old is not None:
        lines = txt.read_text(encoding="ascii").splitlines()
        count, H, D = map(int, lines[0].split())
        need(count == n and D > 0 and H > 0 and len(lines) == n + 1, "Invalid compact header or row count")
        rows = (map(int, line.split()) for line in lines[1:])
        poses = tuple(cert.Pose(Fraction(x, D), Fraction(y, D), Fraction(t, D)) for x, y, t in rows)
        need(data == cert.Certificate(n, Fraction(H, D), poses), "Compact and rational corner poses disagree")
    offers = {"exact": str(data.side), "register_form": reports.claim_value(data.side)}
    for places in (12, 16, 18):
        offers[f"ceiling_{places}"] = cert.ceiling_decimal(data.side, places)
    for value in offers.values():
        reports.admit(data, value)
    info = dict(n=n, revision=REVISION, candidate_sha256=digest(new), candidate_offers_checked=offers,
                scope="Local format and side checks only. No filing or project decision.")
    if txt.exists():
        info.update(compact_sha256=digest(txt), identical_compact_and_corner_poses=True)
    if old is None:
        return info
    prior = reports.parse_certificate(old.read_bytes(), n, "witness-center-basis")
    prior12 = cert.ceiling_decimal(prior.side, 12)
    # A final exact L step contains one arm with floor(S0) axis-aligned squares
    # sharing a centre coordinate. S0 is the side before any final dilation.
    # Area gives floor(S0) >= isqrt(n). A dilation preserves exact alignments.
    aligned = [p for p in prior.poses if 0 in p.basis]
    max_x = max(Counter(p.x for p in aligned).values(), default=0)
    max_y = max(Counter(p.y for p in aligned).values(), default=0)
    layer = dict(axis_aligned_squares=len(aligned), most_sharing_x=max_x,
                 most_sharing_y=max_y, required_long_arm=math.isqrt(n),
                 exact_final_L_excluded_by_alignment=max(max_x, max_y) < math.isqrt(n))
    info.update(reference_sha256=digest(old), reference_ceiling_12=prior12,
                reference_alignment_test=layer,
                strictly_lower_12_place_ceiling=Fraction(offers["ceiling_12"]) < Fraction(prior12))
    return info


def verify(n, new, old, target):
    from sqpack.cli import witness
    from devtools import check_rational_witness_independent as ir
    records = {}
    for kind, path in (("candidate", new), ("independent", new), ("reference", old)):
        if path is None:
            continue
        print(f"  {kind}  {path.name}", flush=True)
        if kind == "independent":
            record = ir.check(path, rational_backend="gmp")
        else:
            s = io.StringIO()
            with contextlib.redirect_stdout(s):
                code = witness.main(["verify", str(path), "--rational-backend", "gmp", "--json"])
            need(code == 0, f"Upstream verification failed for {path}")
            record = json.loads(s.getvalue())
        need(record["n"] == n and record["verification_passed"], f"Verification failed for {path}")
        need(record["pairs_tested"] == n*(n-1)//2, f"Incomplete pair check for {path}")
        records[kind] = record
        save(target(kind), record)
    for key in ("side", "minimum_best_pair_gap", "minimum_containment_clearance"):
        need(Fraction(records["candidate"][key]) == Fraction(records["independent"][key]), f"Routes disagree on {key}")


def process(n, args):
    from devtools import contraction_margin as cm, measure_identity as mi
    filename = f"n-{n:04d}.yaml"
    new, old = (p.resolve()/filename for p in (args.candidates, args.references))
    left = f"SquareMath=witness-center-basis:{old}"
    right = f"candidate=witness-corners:{new}"
    def target(kind):
        return args.out/f"{kind}-n{n:04d}.json"
    def module(fn, kind, params):
        with contextlib.redirect_stdout(io.StringIO()):
            code = fn(["--n", str(n), *params, "--out", str(target(kind))])
        need(code == 0, f"{kind} failed at n={n}")
        return json.loads(target(kind).read_text(encoding="utf-8"))
    before = time.monotonic()
    if args.step == "candidate" or (args.step == "all" and n == 636 and not old.is_file()):
        from devtools import goebel_construction as goebel
        info = claim(n, new, None)
        save(target("offer"), info)
        value = Fraction(info["candidate_offers_checked"]["exact"])
        receipt = goebel.compare("candidate", [(n, value, "SHA-256 " + digest(new))])
        save(target("goebel"), receipt)
        result = receipt["detail"][0]
        print(f"  n={n}  side {result['relation']} {result['goebel']}", flush=True)
        need(result["relation"] == "below", "No strict gain over the classical bound")
        verify(n, new, None, target)
        print(f"n={n}  candidate OK  {time.monotonic() - before:.2f} s", flush=True)
        return
    if args.step in ("all", "claim"):
        save(target("offer"), claim(n, new, old))
    if args.step in ("all", "measure", "full"):
        full = args.step == "full"
        result = module(cm.main, "contraction-full" if full else "contraction",
                        [left, "--against", right] + ([] if full else ["--no-routes"]))
        if not full:
            module(mi.main, "identity", [right, left])
        gain = Fraction(result["contracted_side"]) - Fraction(result["against"]["side"])
        print(f"  n={n}  contracted reference minus candidate  {float(gain):.12g}", flush=True)
        need(gain > 0 and result["against"]["within_margin"] is False, "No gain over contraction")
    if args.step in ("all", "verify"):
        verify(n, new, old, target)
    if args.step == "routes":
        from devtools import upper_bound_sharp_controls as sharp
        rec = json.loads(target("contraction").read_text())
        data = cm.read_certificate(left, n).certificate
        need(rec["certificate"]["sha256"] == digest(old), "Wrong reference")
        contracted = cm.contract(data, Fraction(rec["lambda_star"]))
        need(contracted.side == Fraction(rec["contracted_side"]), "Contraction differs")
        checked = {}
        for label, obj in (("reference", data), ("contracted_reference", contracted)):
            print(f"  n={n}  checking {label}", flush=True)
            verdicts = sharp.decide(obj, cm.PROFILE, rational_backend="gmp")
            need(all(v["passed"] for v in verdicts.values()), f"Reference failed at {label}")
            checked[label] = dict(side=str(obj.side), routes=verdicts)
        save(target("routes"), dict(n=n, revision=REVISION, reference_sha256=digest(old),
                                     backend="gmp", **checked))
    print(f"n={n}  {args.step} OK  {time.monotonic() - before:.2f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--prepare", action="store_true", help="Download pinned source files and install project tools locally")
    parser.add_argument("--project", type=Path, default=PROJECT, help="Path to upstream packing/ directory")
    parser.add_argument("--candidates", type=Path, default=Path("witnesses"))
    parser.add_argument("--references", type=Path, default=Path("references"))
    parser.add_argument("--out", type=Path, default=Path("replay"))
    parser.add_argument("--step", choices=("all", "claim", "measure", "verify", "routes", "full", "candidate"), default="all")
    parser.add_argument("counts", type=int, nargs="*")
    args = parser.parse_args()
    if args.prepare:
        prepare()
        if not args.counts:
            return
    if not args.counts:
        args.counts = sorted(int(p.stem[2:]) for p in args.candidates.glob("n-*.yaml") if p.stem[2:].isdigit())
        if not args.counts:
            parser.error("No n-NNNN.yaml witnesses in " + str(args.candidates))
    project = args.project.resolve()
    check_source(project)
    if project == PROJECT and (HERE/".venv"/PYTHON).is_file() and Path(sys.prefix).resolve() != (HERE/".venv").resolve():
        # A separate process keeps the caller's Python environment unchanged.
        cmd = [str(HERE/".venv"/PYTHON), str(Path(__file__).resolve()), *[s for s in sys.argv[1:] if s != "--prepare"]]
        raise SystemExit(subprocess.run(cmd).returncode)
    os.environ["PACKING_PROJECT_ROOT"] = str(project)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    sys.path[:0] = [str(project), str(project/"src")]
    args.out.mkdir(exist_ok=True, parents=True)
    for n in args.counts:
        process(n, args)


# SHA-256 digests of the required source subset at REVISION, relative to packing/.
FILES = {
    ".python-version": "922fe0c3de073b01988e23348ea184456161678c5e329e6f34be89be24383f93",
    "campaign/README.md": "f8ddb54c4eada334610c9f1d81071962b56edac1a02735c54ffd0a851950aa82",
    "cases/__init__.py": "4fb0b1d1696cdc99dbdb451fde0052a455e91d128da80109978fe0ffb3570400",
    "devtools/__init__.py": "9ac88104b563973f3ce95fe9a202473bf04f596082b3d9f92fa3eaef7b52a958",
    "devtools/acquire_source.py": "e3291bdfaf8d31487d108c629be07306ebc47bf4f0389ecdf3f09d6d028a9d95",
    "devtools/build_bound_citations.py": "60c09b3c5184b8ae63fb892fa020a0e0b05073c9df76542fcbaf5da0f69a23d9",
    "devtools/check_half_angle_area.py": "55888aae9034e9661b72318b516a465661a624276fcd8a2bf0b11d4f50cb70b8",
    "devtools/check_math_spans.py": "8e97a29159184ce1740be5b6fd35aba89e60198957e82edcd22698eab3ce112a",
    "devtools/check_rational_witness_independent.py": "389d866d365685d51c065b981465c168cc2bd7acfb686d6d15b3d7290a73a491",
    "devtools/check_source_coverage.py": "1b7513b3cf7226fb755b5b2b14948d5a2c9c338972ec5b12d4f9a497dc689f9a",
    "devtools/construction_checker.py": "61086840a9f1563c71f8966590c52e0f4ca126c49455a9d851b1f0113ec0afc6",
    "devtools/contraction_margin.py": "d30a3b9dee254000b2b526b2700d3b9f12133e609903ce5cad9fb27aa664eed0",
    "devtools/couzo_678_replay.py": "21d949bc1e89bbe3950a41a2d2d82f5d93c99051805a8b79a7b1a6496d5043d8",
    "devtools/couzo_extended_reports.py": "633f594c2ce702b0f49e648326ad762ca1b0a01e656e292c865d96c3e3488245",
    "devtools/couzo_followup_reports.py": "925e826a24256aeadb885cb6f40ac2461bbc4cd84634534432696e564d7435b5",
    "devtools/couzo_refinement_reports.py": "325ae9e8bbc0a81294b77ce58f7fb81a6e15aaf14b8801b1bbbbe5d4a46d205b",
    "devtools/decimal_pose_margins.py": "aefca35423e06d37d3d66bc17dba17be823c1a8e8f89509e47c4c0f513715261",
    "devtools/evand_arrangement_reports.py": "c35d4016015fd9f82753016edd109ec44a7019270b68929fbbf2bb22b6326665",
    "devtools/evand_exact_certificates.py": "ad6d1fc3bbf9473b4b791d32afddc57075ac7a8a66af84f385efa68a347ef160",
    "devtools/evand_hunt_reports.py": "722557f61e1b46d46abf3be7b09eb875e95764e97e5accb593ec3360400aa276",
    "devtools/exact_sides.py": "7b322a0e0d5c5c20b99fb30b95a5a04e570c1fb0672680b65887cba4a583a12b",
    "devtools/goebel_construction.py": "a09dee31b319b2bd6d8bc938a0ba40ee32d2d3f5731e6df0e9001eab8e4b7870",
    "devtools/gupta_refinement_reports.py": "04307ae179571005c7f066adfe5d30885fcfc03f1f4da138abc6c7c07a185b9f",
    "devtools/import_half_angle_witness.py": "7b344bcca9c577ef7d21c796deec4abb11103a3c1a4e014c7065833ac6f58a1a",
    "devtools/measure_identity.py": "a9909f5d5263b6c6954e1558e9129d10eae99b93056dddd147a2fb8149555123",
    "devtools/migrate_math.py": "8bb8dbc262c4554622a2e37878478d1467db370f6f891a61a4dcf42949aaeb92",
    "devtools/refinement_packets.py": "3de5d7961c47a35b737736c6014ca39aedd8467df7b669c07cace03cf9276419",
    "devtools/register_regularized_bounds.py": "3d09ca362dfe6ddc175a6ee996df4917b6120bb06059db3b5213714e413b68b4",
    "devtools/retained_data.py": "903da6645463d2cd82d6f4642202c0bd814e4ac29cd7072fd249c14ae6052fd6",
    "devtools/ryxu_arrangement_reports.py": "b2383e10eef32d2098711be712bcdb932c41ad6648cff7a0cc2442f1a6609aad",
    "devtools/ryxu_house_links.py": "4b570e13fe3fface05809b0db299bea3b497c63390796274401cc2bf111257eb",
    "devtools/ryxu_radical_n51.py": "051e82fa080f5b942f993d395f7f0f79beb38639d5aee724d12dde5cb714e2ef",
    "devtools/squish_followup_packets.py": "6d87568f34003c11f5c04d289a080bb5357f0cdcec601201615a8e959e677b2d",
    "devtools/squish_second_update_confirmation.py": "f65259d354c51d81829bcaf446bcb0bb19bb39c56cd00dc39a28f39363c08675",
    "devtools/squish_second_update_house_links.py": "a0ac7353cc848d5fbf4fb2330dc8967b6b7ff38f1450bf798b54883f98398e4a",
    "devtools/squish_second_update_packets.py": "1aa77f4ac3410826151c426f0ffa05a2383028a13360e59fa8ba2b85c38617f5",
    "devtools/squish_upper_bound_packets.py": "3d6aae5f9642f09464ab3d3e3932f38d04221cfea7e3c2cba7e919d0a58bb9c5",
    "devtools/upper_bound_packets.py": "c343298e8bb6d25d71b9ea7bf416513acf27906d0912e8cdf02307bee9e140e8",
    "devtools/upper_bound_reports.py": "94dae3d42d77ff98c1bd4e16be81cc5a248d2cc1790573c5f8c65f86c4d869b4",
    "devtools/upper_bound_sharp_controls.py": "bb133329589d61cbc0d43f073612e4c7ff73b84b2494f4fc6e5f336d865e05ec",
    "frontier/README.md": "d29cd2274e7dbdcabc809494664e6828de9c02d361cd22b4c505eb63a0c6ee88",
    "pyproject.toml": "00a4fc6c51a6ca85b4255d30508e1f77b9f2c321b5b7cecc016aa57ab0b2970a",
    "src/sqpack/__init__.py": "a1945b4bc45e6ece266d3f63cb328a3cd6f280e646d73b63c3cbe606e42fe19e",
    "src/sqpack/assurance.py": "6e4f162ef2fcc4f23d23e2eb9ac9706ad4d032a6e033f713d637c939f1ef13b1",
    "src/sqpack/cli/__init__.py": "cb3f3ef5c4c4d74367bc33169612a3e70c8c096e880c4869983718d237ffcb54",
    "src/sqpack/cli/witness.py": "30fc24001c3a304bf4d28a0539bf0d05a066e4241dc4b1f15a4da3a1b34acda2",
    "src/sqpack/field.py": "734a645d9b95bf43018b1d9662cf255fbf3b834b74ae5e1f10dcf2455a0e3de6",
    "src/sqpack/kingbird_catalogue.py": "9ec08b030c405a8e58c2ef3bc375dd00feb9b7904240ce9383c70ae26f924b50",
    "src/sqpack/known_best.py": "97885de2c3ecf060adc257e90bf365312d2d3b651a75be58b6a53502ad5282ae",
    "src/sqpack/project.py": "2d9668f7853693910a91198c57c917f0d731890a86ec114931d975849408a0f7",
    "src/sqpack/promote/enclose.py": "d36d74ded3ecc8a4db3beda66fae4623a8011ab9d8f9e2be5531025295877b56",
    "src/sqpack/promote/interval.py": "6ac604ffa1220c6b886fb91e4b2b56683df93f84172b74bc7229e575e2050805",
    "src/sqpack/promote/interval_verify.py": "0fafebee97f5a7977023daf7c9e5367c494c5c42d43da6fd5bd59bee27e6a66c",
    "src/sqpack/retained_json.py": "2a2578714e8d327737bb7e1ad95b93bc4cb00c3a9f8ef326084b5d7340d7bd18",
    "src/sqpack/verify.py": "56bc5b9f690b054ba30e82547dea4aa9d0ccea0a2b1827fab28fcc4e98677337",
    "src/sqpack/witness.py": "17fb342dddb896054ef0704dae06854d87de6ec152903f3955496d2cf9bc55ca",
    "src/sqpack/yamlio.py": "34199e6fdbb2ee8ef0a657cd3f9f3bcea9982915feebefaa5b7413e771188e8b",
    "uv.lock": "b77b5ece68f89ca9e09157b6e0585b2fb87ff7e3d31109ecc822939e4418c3ab",
    "witnesses/witness.schema.yaml": "754ddd6eea0558344c174302318ed1e7235d9665f37ef4f6fdea1f1e627664dc"
}

if __name__ == "__main__":
    main()
