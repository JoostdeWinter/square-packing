"""Rejection tests for the algebraic verifier."""
import copy
from check327 import check, Path, json
from vertices327 import check as independent

original = json.loads(Path(__file__).with_name('packing327.json').read_text())
check(original)
independent(original)
for name in ['count', 'overlap', 'outside', 'tiny violation', 'wrong side',
             'wrong bracket', 'malformed number', 'wrong angle']:
    data = copy.deepcopy(original)
    rows = data['squares']
    if name == 'count':
        rows.pop()
    elif name == 'overlap':
        rows[-1] = rows[0]
    elif name == 'outside':
        rows[0][0] = [1, 0]
    elif name == 'tiny violation':
        rows[27][0] = [10**82, 5*10**81 - 1]
    elif name == 'wrong side':
        data['H'][1] += 1
    elif name == 'wrong bracket':
        data['root_lo'] += 10
    elif name == 'malformed number':
        rows[0][0][0] = 0
    elif name == 'wrong angle':
        rows[0][2] = 'z'
    for test in (check, independent):
        try:
            test(data)
        except (ValueError, ArithmeticError) as error:
            print(test.__module__, name, 'rejected', error)
        else:
            raise RuntimeError(f'Corrupt input accepted at {name}')
