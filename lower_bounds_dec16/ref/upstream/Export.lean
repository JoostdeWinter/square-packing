import SquarePacking.Finite.Endpoints

/- Compare the exact board data used in the proof with the verification table. -/
open SquarePacking.Finite

def main : IO Unit := do
  for r in endpoints do
    IO.println s!"{r.count} {r.scaled} {r.certified.toNat}"
