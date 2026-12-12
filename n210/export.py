"""Re-create the centre-basis rational witnesses from the half-angle certificates."""
from pathlib import Path
from verify_cert import parse

for path in sorted(Path('rational').glob('n*.cert')):
    n,S,q=parse(path)
    out=f"""softschema:
  contract: packing.squares:Witness/v2
  schema: https://github.com/jlevy/squares/blob/main/packing/witnesses/witness.schema.yaml
  envelope: witness
  status: enforced
witness:
  id: W-de-winter-n{n}-bend
  n: {n}
  side: '{S}'
  square_size: '1'
  representation: center-basis
  scalar:
    kind: rational
  coordinates:
    origin: lower-left
    axes: x-right-y-up
    angle_unit: not-applicable
  claim:
    coordinate_provenance: reported
    method: exact-algebraic
    limitations: Rational upper-bound witness for a refinement of a known layout. No optimality claim.
  squares:
"""
    for i,(x,y,c,s) in enumerate(q,1):
        out+=f"  - id: {i}\n    center: ['{x}', '{y}']\n    basis: ['{c}', '{s}']\n"
    Path(f'witnesses/n-{n}.yaml').write_text(out)
