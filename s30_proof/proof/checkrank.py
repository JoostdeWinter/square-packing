"""Recompute the permutation and ray obligations for RankSpan.md."""
from pathlib import Path
import subprocess as sp
import sys
import tempfile


def rank_proof(directory, sanitize=False, cxx="g++"):
    base=Path(__file__).resolve().parent
    def run(folder,name):
        command='import sys,runpy;sys.path.insert(0,".");runpy.run_path('+repr(name)+',run_name="__main__")'
        return sp.check_output([sys.executable,'-IB','-c',command],cwd=base/folder)
    rays=run('rays','count.py')
    if rays.splitlines()!=(base/'rays/count.log').read_bytes().splitlines():
        raise ValueError('Mismatch in moving-rank patterns')
    flags=[cxx,'-std=c++17','-O3']
    if sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    target=Path(directory)/'moving'
    sp.run(flags+['moving.cpp','-o',str(target)],cwd=base/'rank',check=True)
    data=run('rank','patterns.py')
    answer=sp.check_output([target],input=data,cwd=base/'rank')
    if not answer.strip().endswith(b'PASS'):
        raise ValueError('Incomplete moving-rank result')
    print(answer.decode().strip(),flush=True)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        rank_proof(d)
