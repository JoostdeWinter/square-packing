# Checks the frozen Gemini W1b package against the 403 W1a survivors and the 8,400-row list.
# Run from this directory: python3 -I check_w1b.py   (standard library only)
import csv, hashlib, io, zipfile
Z = "w1b_verifier_frozen.zip"
print("W1b ZIP SHA-256:", hashlib.sha256(open(Z, "rb").read()).hexdigest())
z = zipfile.ZipFile(Z)
sums = z.read("w1b_verifier/SHA256SUMS").decode().replace("\r", "").split("\n")
bad = 0
for line in sums:
    if not line.strip(): continue
    h, name = line.split(maxsplit=1); name = name.lstrip("*")
    if hashlib.sha256(z.read("w1b_verifier/" + name)).hexdigest() != h: bad += 1; print("MISMATCH", name)
print("manifest entries checked:", sum(1 for l in sums if l.strip()), "mismatches:", bad)
L = [" ".join(l.split()[:21]) for l in open("assignments.txt") if l.strip()]
U = set(" ".join(l.split()) for l in open("w1a_survivors_403.txt"))
rows = list(csv.DictReader(io.StringIO(z.read("w1b_verifier/logs/results_all.csv").decode())))
mine = {i + 1 for i, l in enumerate(L) if l in U}
flag = {int(r["ref_row"]) for r in rows if r["in_403"] == "1"}
print("list rows:", len(L), "| W1b result rows:", len(rows), "| PASS:", sum(r["verified"] == "PASS" for r in rows))
print("W1a survivors found in list:", len(mine), "of", len(U))
print("W1b priority flags equal W1a survivors:", mine == flag)
print("all W1a survivors PASS in W1b:", all(r["verified"] == "PASS" for r in rows if int(r["ref_row"]) in mine))
print("rows with no-op steps:", [r["ref_row"] for r in rows if r["noop_ops"] != "0"])
