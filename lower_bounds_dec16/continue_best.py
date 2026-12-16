"""Complete the strongest table after the original full 817-row standalone replay."""
import argparse
import csv
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit('Enable Python assertions.')
ROOT = Path(__file__).resolve().parent
ORIGINAL = 'a766629d04043afe4205276037ccbda2d0b81441a34e8fca95a52746009e1e71'
# These files changed for presentation, scheduling and native Windows builds.
# None supplies a witness or the geometry reused below.
UPDATED = {
    'README.md', 'VERIFICATION.md', 'index.html', 'verify.py',
    'frontier/periodic/local.py', 'frontier/periodic/supplement.py',
    'frontier/strong/local.py', 'frontier/polish/checked.py',
    'frontier/strict/checked.py',
}


def check_original(folder):
    """Read the old extraction as data only. Never invoke code from it."""
    pinned = (ROOT / 'accelerated/original.sha256').read_bytes()
    if sha256(pinned).hexdigest() != ORIGINAL:
        raise ValueError('The reference manifest is damaged. Extract the new archive again.')
    if (folder / 'SHA256SUMS').read_bytes() != pinned:
        raise ValueError('This is not the expected original extraction. Select the folder containing its SHA256SUMS.')
    files = pinned.decode('utf-8').splitlines()
    for line in files:
        digest, name = line.split('  ', 1)
        if sha256((folder / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'The original copy differs at {name}.')
        if name not in UPDATED and sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'The new copy differs from the original proof data at {name}.')
    print(f'Matched the original manifest and all {len(files):,} listed files.', flush=True)


def check_overlap():
    """Confirm every direct row sharing a proof ID is identical in both ledgers."""
    from cpu import needed
    def rows(name):
        with (ROOT / name).open(encoding='ascii', newline='') as f:
            return list(csv.DictReader(f))
    old, new = rows('standalone.csv'), rows('best.csv')
    prior = {r['n']: r for r in old}
    old_ids, new_ids = needed(old), needed(new)
    reuse = old_ids & new_ids
    same = [r for r in new if r['proof'] in reuse]
    assert len(old) == len(new) == len(prior) == len({r['n'] for r in new}) == 817
    assert (len(old_ids), len(new_ids), len(reuse), len(same)) == (174, 310, 21, 66)
    assert all(r == prior[r['n']] for r in same)
    assert reuse - {r['proof'] for r in same} == {'fractional', 'refit'}
    print('66 matching rows in 19 proofs plus two shared prerequisites. '
          '289 further jobs cover 751 rows.', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('original', type=Path, help='original extracted folder containing SHA256SUMS')
    parser.add_argument('--jobs', type=int, default=1, help='number of parallel proof jobs')
    parser.add_argument('--resume', action='store_true', help='save and resume your own completed follow-up jobs')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check-only', action='store_true', help='check files and overlap only')
    mode.add_argument('--standalone-passed', action='store_true',
                      help='I already ran the full original --replay standalone without a case filter '
                           'and saw PASS 174 shared certificates with exit code zero')
    args = parser.parse_args()
    if args.jobs < 1 or (os.name == 'nt' and args.jobs > 61):
        parser.error('Use a positive number of jobs, at most 61 on Windows.')
    try:
        folder = args.original.expanduser().resolve()
        if not folder.is_dir() or not (folder / 'SHA256SUMS').is_file():
            raise ValueError('Select the extracted original folder containing SHA256SUMS.')
        check_original(folder)
        import setup_check
        setup_check.integrity()
        check_overlap()
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print('File checks cannot establish whether a previous replay passed.', flush=True)
    if args.check_only:
        print('Files and overlap only. No geometry checked.')
        return 0
    print('Conditional replay based on your confirmation of the original full standalone run. '
          'Expected result is PASS 289 shared certificates and 21 reused checks.', flush=True)
    result = subprocess.run([sys.executable, '-B', ROOT / 'verify.py', '--replay', 'best',
                             '--fast', '--after-standalone', '--jobs', str(args.jobs), *(['--resume'] if args.resume else [])], cwd=ROOT)
    if result.returncode:
        print('STOP. The remaining proofs did not complete successfully.', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
