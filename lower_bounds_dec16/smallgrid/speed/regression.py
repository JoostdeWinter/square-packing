"""Use original #1246 diagnostics with the two extra caches initialized."""
from pathlib import Path
import tempfile,sys,subprocess
root=Path('../../ref').resolve()
sys.path.insert(0,str(root))
import local_check,controls
local_check.ROOT=Path.cwd()
local_check.HARNESS=local_check.HARNESS.replace('"quick.cpp"','"integer.cpp"').replace('    angles.clear();','    angles.clear();\n    directions.assign(1,Direction{});').replace('    std::cout << short_clip', '    r.inner = area_mass(W(2)*(X-x)*(Y-y),r);\n    std::cout << short_clip')
local_check.main(10000)
def build(work,**kw):
 assert kw.get('sanitize')
 out=work/'quick'
 subprocess.run(['c++','-std=c++17','-O2','-fsanitize=undefined','-fno-sanitize-recover=all','integer.cpp','-o',out],check=True)
 return out
controls.replay.build=build
with tempfile.TemporaryDirectory() as d:
 controls.geometry_controls(Path(d))
