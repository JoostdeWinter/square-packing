"""Audit the written record of each check. No geometry is inferred from a log."""
from fractions import Fraction as Q
import hashlib
from math import isqrt
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
UNIT = 2**48


def ceiling_root(n):
    """Upper rational enclosure of the irrational roots used in the survey."""
    scale = 10**20
    m = isqrt(n * scale**2) + 1
    assert (m-1)**2 < n * scale**2 < m**2
    return Q(m, scale)


def comparison_bound(value):
    """The five radical expressions in the open portion have just two forms."""
    if 'sqrt' not in value:
        return Q(value)
    groups = re.fullmatch(
        r'\((\d+)\*sqrt\((\d+)\)\+(\d+)\)/(\d+)(\+2\*sqrt\(2\))?', value)
    assert groups
    a, n, b, d = map(int, groups.groups()[:4])
    extra = 2 * ceiling_root(2) if groups[5] else Q(0)
    return (a * ceiling_root(n) + b) / d + extra


def check_record(row, name, digest, whole):
    n, side = int(row['n']), Q(row['side'])
    data = (ROOT / name).read_text().splitlines()
    assert data
    if data[0].startswith('checker '):
        assert data[0] == 'checker quick.cpp sha256 ' + digest
    got = {}
    summaries = []
    for line in data:
        fields = line.split()
        if not fields:
            continue
        code = fields[0]
        if code == 'grid':
            assert int(fields[1]) == n and Q(fields[3]) == side
            assert Q(fields[5]) == Q(row['mass'])
        if code in ('bin', 'full', 'x', 'y'):
            assert len(fields) in (6, 9)
            edge = 'full' if code == 'bin' else code
            j, depth, nodes, leaves = map(int, fields[1:5])
            least = int(fields[5] if len(fields) == 6 else fields[7])
            assert 0 <= j < 84 and 1 <= depth <= 8
            assert nodes >= leaves > 0 and least >= UNIT
            assert (edge, j) not in got
            got[edge, j] = nodes, least
        if code == 'PASS':
            if fields[1] == 'ALL':
                spec = fields[2].split('_')
                assert int(spec[0]) == n and Q(spec[1]) == side
                assert ('all' in spec) == whole
            elif fields[1].isdigit():
                assert int(fields[1]) == n and fields[2] == 'side'
                assert Q(fields[3]) == side
                assert ('whole' in fields) == whole
            else:
                i = 2 if fields[1] == 'grid' else 1
                assert fields[i] == 'n='+str(n)
                assert fields[i+1].startswith('L=') and Q(fields[i+1][2:]) == side
            roots = 'roots' if 'roots' in fields else 'bins'
            assert int(fields[fields.index(roots)+1]) == (84 if whole else 168)
            nodes = int(fields[fields.index('nodes')+1])
            least = int(fields[fields.index('least')+1])
            assert nodes > 0 and least >= UNIT
            summaries.append((nodes, least))
    assert summaries, name
    if got:
        edges = ['full'] if whole else ['x', 'y']
        assert set(got) == {(edge,j) for edge in edges for j in range(84)}, name
        assert summaries[0] == (sum(v[0] for v in got.values()),
                                min(v[1] for v in got.values())), name
    else:
        # Some original runs retained only an aggregate. A fresh geometric
        # replay still computes every root, starting at default depth.
        assert whole and any('roots 84 ' in s for s in data), name
    return len(got)


def check(catalog, comparisons, expected):
    active = {int(r['n']) for r in comparisons if r['status'] == 'open'}
    assert expected == active
    prior = {int(r['n']): Q(r['prior']) for r in comparisons}
    for r in comparisons:
        if r['status'] == 'open':
            assert Q(r['prior']) >= comparison_bound(r['survey'])
    assert {int(r['n']) for r in catalog.values()
            if Q(r['side']) > prior[int(r['n'])]} == active
    print('PASS conservative comparisons and direct improvements for', len(active), 'counts')
    digest = hashlib.sha256((ROOT / 'quick.cpp').read_bytes()).hexdigest()
    full_details = 0
    summaries = 0
    for tag, row in catalog.items():
        assert (ROOT / row['witness']).is_file()
        if row['kind'] == 'join':
            text = (ROOT / row['whole_log']).read_text()
            assert 'PASS low wall' in text and 'PASS corner roots 84' in text
            assert 'PASS wall roots 82' in text
            assert all(int(z) >= UNIT for z in re.findall(r'least (\d+)', text))
            continue
        assert row['whole_log'] or row['kind'] == 'finite'
        if row['kind'] == 'finite':
            assert row['strip_log']
        for key in ('whole_log','strip_log'):
            if row[key]:
                count = check_record(row, row[key], digest, key == 'whole_log')
                full_details += count
                summaries += int(count == 0)
    print('PASS archived records with', full_details, 'root entries and',
          summaries, 'aggregate-only records')


def check_batch(filename, catalog, chosen):
    """Match the separate whole-board run to the target certificate IDs."""
    source = (ROOT / 'logs' / filename).read_text()
    assert hashlib.sha256((ROOT / 'quick.cpp').read_bytes()).hexdigest() in source
    seen = set()
    for line in source.splitlines():
        if ' PASS ' not in line:
            continue
        fields = line.split()
        tag = fields[0]
        assert tag in chosen and tag not in seen, tag
        seen.add(tag)
        row = catalog[tag]
        assert fields[1:4] == ['PASS',row['n'],'side']
        assert Q(fields[4]) == Q(row['side'])
        assert fields[5:10] == ['whole','board','bins','84','nodes']
        assert int(fields[10]) > 0 and fields[11] == 'least'
        assert int(fields[12]) >= UNIT and fields[13] == 'cpu' and Q(fields[14]) > 0
    assert seen == chosen
    assert f'PASS all {len(seen)} whole-board witnesses' in source
    print('PASS', len(seen), 'whole-board records in', filename)


def check_plan(records, catalog, targets):
    """Match each line of the review plan to the rows it certifies."""
    groups = {}
    for mode in ('standalone', 'best'):
        for n, row in targets[mode].items():
            groups.setdefault(row['certificate'], {}).setdefault(mode, set()).add(n)
    assert len(groups) == len(records)
    assert set(groups) == {r['certificate'] for r in records}
    for r in records:
        tag = r['certificate']
        group = groups[tag]
        assert r['phase'] == ('1' if 'standalone' in group else '2')
        assert r['source_n'] == catalog[tag]['n'] and r['side'] == catalog[tag]['side']
        assert Q(r['cpu_seconds']) > 0
        for key,mode in [('standalone_counts','standalone'),('strongest_counts','best')]:
            assert set(map(int,r[key].split())) == group.get(mode, set())
    print('PASS staged review plan with',len(records),'distinct full-board proofs')
