#!/usr/bin/env python3
"""Arithmetic audit and complete or incremental replays of selected proofs."""
import argparse
import csv
from fractions import Fraction as Q
import hashlib
from math import isqrt
from pathlib import Path
import resource
import sys
import tempfile
import time

if not __debug__:
    raise SystemExit('Python assertions must be enabled.')
sys.dont_write_bytecode = True
import check
import auditlog
import extension
import gridverify
import replay

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def hashes():
    for name in ['source.sha256', 'fields.sha256', 'SHA256SUMS']:
        for line in (ROOT / name).read_text().splitlines():
            expected, path = line.split('  ', 1)
            assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected, path
    print('PASS file integrity')


def infer(n, m, side):
    """Use deletion, optionally after placing an integer border."""
    j, k = isqrt(n), isqrt(m)
    if j > k or n + k*k - j*j < m:
        return None
    return side - (k-j)


def closure(inputs):
    result = {}
    for tag, (m, side) in inputs.items():
        for n in range(1, 325):
            endpoint = infer(n, m, side)
            if endpoint is not None and endpoint > result.get(n, 0):
                result[n] = endpoint
    return result


def masses(catalog):
    values = {}
    cached = {}
    for tag, row in catalog.items():
        n, side = int(row['n']), Q(row['side'])
        kind = row['kind']
        assert 1 <= n < 325 and isqrt(n) < side < isqrt(n)+1
        if kind == 'grid':
            m, L, total, _ = gridverify.load(ROOT / row['witness'], mass_only=True)
            assert (m,L) == (n,side)
        elif kind in ('finite','board'):
            if n not in cached:
                old, total = extension.check_total(n)
                cached[n] = old, total
            old, total = cached[n]
            assert Q(row['core_side']) == old and side > old
        else:
            assert kind == 'join'
            k = isqrt(n)
            m,L,coeff = check.calculation(k)
            assert (m,L) == (n,side)
            d = side-k-Q(1,2)
            total = coeff[0] + d*coeff[1] + d*d*coeff[2]
        assert total == Q(row['mass']) and 0 < total < n, tag
        values[tag] = n, side
    assert len(set(values.values())) == len(values)
    print('PASS', len(values), 'exact masses, including every archived witness')
    return values


def audit(catalog):
    inputs = masses(catalog)
    comparison = rows('comparison.csv')
    prior = {int(r['n']):Q(r['prior']) for r in comparison}
    assert len(prior) == len(comparison) == 324
    assert set(prior) == set(range(1,325))
    best = closure(inputs)
    expected = {n for n,v in best.items() if v > prior[n]}
    auditlog.check(catalog, comparison, expected)
    result = {}
    for mode in ('best', 'economy', 'standalone'):
        table = rows('results.csv' if mode == 'best' else mode+'.csv')
        lookup = {int(r['n']):r for r in table}
        assert len(lookup) == len(table) and set(lookup) == expected
        chosen = {r['certificate'] for r in table}
        assert chosen == {tag for tag, row in catalog.items() if int(row[mode])}
        if mode == 'standalone':
            assert all(catalog[tag]['whole_log'] and catalog[tag]['whole_cpu_s']
                       and catalog[tag]['kind'] != 'join' for tag in chosen)
        claim = best if mode == 'best' else closure({tag:inputs[tag] for tag in chosen})
        for n,row in lookup.items():
            tag = row['certificate']
            m, side = inputs[tag]
            target = Q(row['side'])
            assert row['relation'] == '>' and m == int(row['source_n'])
            assert target == infer(n,m,side) == claim[n]
            assert int(row['border_width']) == isqrt(m) - isqrt(n)
            assert int(row['deleted']) == n + isqrt(m)**2 - isqrt(n)**2 - m
            assert target > prior[n] == Q(row['prior'])
            assert Q(row['gain_exact']) == target-prior[n]
        print('PASS', mode, len(table), 'lower bounds from', len(chosen), 'direct proofs')
        result[mode] = lookup
    auditlog.check_plan(rows('review-plan.csv'), catalog, result)
    main = {r['certificate'] for r in result['best'].values()}
    alone = {r['certificate'] for r in result['standalone'].values()}
    auditlog.check_batch('standalone.txt', catalog, alone)
    if (ROOT / 'logs/remaining.txt').exists():
        auditlog.check_batch('remaining.txt', catalog, main - alone)
    implications = rows('all_implications.csv')
    found = set()
    for row in implications:
        n = int(row['n'])
        key = row['certificate']
        m, side = inputs[key]
        assert int(row['source_n']) == m
        assert infer(n,m,side) == Q(row['side']) > prior[n]
        found.add((n,key))
    count = sum(1 for m,side in inputs.values() for n in prior
                if (infer(n,m,side) or 0) > prior[n])
    assert len(found) == count == len(implications)
    print('PASS',count,'direct and derived claims including superseded endpoints')
    return result


def cpu():
    return sum(r.ru_utime+r.ru_stime for r in
               (resource.getrusage(resource.RUSAGE_SELF),resource.getrusage(resource.RUSAGE_CHILDREN)))


def hints(row, strips):
    # An old log suggests how much refinement to allow. It can never approve
    # a bin. Invalid or absent hints can safely be replaced with an empty dict.
    key = 'strip_log' if strips else 'whole_log'
    if not row[key]:
        return {}
    depths = {}
    for line in (ROOT / row[key]).read_text().splitlines():
        words = line.split()
        if len(words) >= 3 and words[0] in ('bin','full','x','y'):
            name = 'full' if words[0] == 'bin' else words[0]
            j,d = int(words[1]),int(words[2])
            assert 0 <= j < 84 and 1 <= d <= 8
            depths[name,j] = d
    return depths


def run(options, catalog, chosen):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        executables = {}
        meshes = set()
        start = cpu()
        t0 = time.monotonic()
        for tag in sorted(chosen, key=lambda t:(int(catalog[t]['n']),t)):
            row = catalog[tag]
            n, side = int(row['n']), Q(row['side'])
            before = cpu()
            print('Checking',tag,flush=True)
            if row['kind'] == 'join':
                mesh = check.PLAN[isqrt(n)][0]
                if options.whole and mesh not in meshes:
                    # Use the original angular schedule and low-angle wall checker.
                    original = check.geometry.compile_checker(work, 'coverage')
                    check.periodic.verify(work, original, options.workers, mesh)
                    meshes.add(mesh)
                elif not options.whole:
                    print('Using the cited local wall and corner lemmas for mesh',mesh)
            else:
                grid = row['kind']=='grid'
                path = ROOT / row['witness'] if grid else None
                strips = row['kind']=='finite' and not options.whole
                mode = row['engine' if strips else 'whole_engine'] or 'quick'
                if options.reference:
                    mode = 'reference'
                elif options.hull:
                    mode = 'hull'
                elif options.quick:
                    mode = 'quick'
                assert mode in ('reference','hull','quick')
                if mode not in executables:
                    executables[mode] = replay.build(work, reference=options.reference,
                        sanitize=options.sanitize, native=options.native, hull=mode=='hull')
                exe = executables[mode]
                replay.verify(exe,options.workers,n,side,witness=path,strips=strips,
                              hints=hints(row,strips),reference=options.reference)
            print(tag,round(cpu()-before,3),'CPU seconds',flush=True)
        print('PASS',len(chosen),'selected proofs',round(cpu()-start,2),'CPU seconds',
              round(time.monotonic()-t0,2),'elapsed seconds')
        if not options.whole and any(catalog[t]['kind'] in ('finite','join') for t in chosen):
            print('The incremental replay assumes the cited original coverage premises.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',choices=['best','economy','standalone','remaining','history'])
    parser.add_argument('--certificate',type=str,nargs='+',
                        help='choose individual catalog IDs with --replay history')
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--case',type=int,nargs='+',help='target counts, including transfers')
    parser.add_argument('--whole',action='store_true',help='redo the inherited geometry too')
    engine = parser.add_mutually_exclusive_group()
    engine.add_argument('--hull',action='store_true',help='force the convex hull implementation')
    engine.add_argument('--quick',action='store_true',help='force lattice octagon integration')
    engine.add_argument('--reference',action='store_true',help='use the unmodified source checker')
    parser.add_argument('--native',action='store_true',help='optimize for this CPU')
    parser.add_argument('--sanitize',action='store_true',help='turn on the undefined-behavior sanitizer')
    opt=parser.parse_args()
    if opt.replay in ('standalone', 'remaining'):
        opt.whole=True
    if opt.replay=='remaining' and opt.case:
        parser.error('Use --replay best --whole with --case to select counts.')
    if opt.certificate and opt.replay!='history':
        parser.error('--certificate applies only to --replay history.')
    if opt.workers < 1:
        parser.error('Set --workers to a positive integer.')
    if not opt.replay and (opt.case or opt.whole or opt.reference or opt.hull or opt.quick or opt.native or opt.sanitize):
        parser.error('Choose a replay mode for geometric checks.')
    hashes()
    lines=rows('catalog.csv')
    catalog={row['certificate']:row for row in lines}
    assert len(lines)==len(catalog)>0
    maps=audit(catalog)
    if not opt.replay:
        print('Arithmetic and log audit only. Use --replay standalone for fresh whole-board checks.')
        return
    if opt.replay == 'remaining':
        strongest = {row['certificate'] for row in maps['best'].values()}
        standalone = {row['certificate'] for row in maps['standalone'].values()}
        chosen = strongest - standalone
        print('Additional full-board proofs only. This run omits the',
              len(strongest & standalone), 'proofs shared with the standalone table.')
    elif opt.replay == 'history':
        if opt.case:
            parser.error('For --case choose best, economy or standalone.')
        chosen=set(opt.certificate or catalog)
        if not chosen.issubset(catalog):
            parser.error('Unknown certificate ID.')
    else:
        lookup=maps[opt.replay]
        if opt.case and any(n not in lookup for n in opt.case):
            parser.error('Requested count absent from results.csv.')
        chosen={lookup[n]['certificate'] for n in (opt.case or lookup)}
    run(opt,catalog,chosen)
    if opt.replay == 'remaining':
        print('Use together with a successful --replay standalone on this same release.')
    if opt.certificate:
        deductions = {}
        for row in rows('all_implications.csv'):
            if row['certificate'] not in chosen:
                continue
            n = int(row['n'])
            if n not in deductions or Q(row['side']) > Q(deductions[n]['side']):
                deductions[n] = row
        print(len(deductions), 'improved counts from the selected certificates')
        for n,row in sorted(deductions.items()):
            print('s(' + str(n) + ') >', row['side'], 'from', row['certificate'])


if __name__=='__main__':
    main()
