"""Optional check using PyYAML and jsonschema. Supply SquareMath's witness.schema.yaml."""
import sys
import yaml,jsonschema
from pathlib import Path
from fractions import Fraction as F
from verify_cert import parse
schema=yaml.safe_load(Path(sys.argv[1]).read_text())
validator=jsonschema.Draft202012Validator(schema)
for path in sorted(Path('rational').glob('n*.cert')):
    n,S,q=parse(path)
    w=yaml.safe_load(Path(f'witnesses/n-{n}.yaml').read_text())['witness']
    validator.validate(w)
    data=[tuple(map(F,s['center']+s['basis'])) for s in w['squares']]
    if w['n']!=n or F(w['side'])!=S or data!=q:raise ValueError(n)
    print('PASS',n,'schema and exact equality of all centres, bases and container side')
