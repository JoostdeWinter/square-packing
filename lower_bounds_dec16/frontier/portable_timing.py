"""Portable clocks and the Windows build of the inherited mesh-16 wall checker."""
import os
import subprocess
import time
from pathlib import Path

WINDOWS = os.name == 'nt'
UNIT = 'elapsed' if WINDOWS else 'CPU'

def clock():
    if WINDOWS:
        return time.monotonic()  # os.times() omits child CPU on Windows.
    t = os.times()
    return time.process_time() + t.children_user + t.children_system

def trap_wall(work, name, *flags):
    """GCC trap instrumentation keeps UB fatal without a libubsan dependency."""
    assert name == 'wall'
    target = Path(work)/'wall.exe'
    src = Path(__file__).resolve().parent/'periodic/upstream/wall.cpp'
    args = [os.environ.get('CXX','g++'), '-std=c++17','-O3',
            '-fsanitize=undefined','-fno-sanitize-recover=all','-fsanitize-trap=undefined',
            *flags, src, '-o',target]
    subprocess.run(args,check=True)
    return target
