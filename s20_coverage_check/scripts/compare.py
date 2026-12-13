#!/usr/bin/env python3
"""
Independent verifier and comparator for s(20) = 5 assignment coverage (SPEC-v2.md, Section 6 & 7).

Independently constructs the 44 marks, the 8 D4 isometries from coordinates,
verifies group axioms and the 6,787-orbit census, validates both L' and L,
expands stabilizer images, and checks coverage L' <= closure(L).
"""

import argparse
import hashlib
import os
import sys
import tempfile
from collections import Counter

SCALE = 10
BOARD_S = 50
NUM_MARKS = 22
NUM_TILES = 20
FULL_MASK = (1 << NUM_MARKS) - 1


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


class Symmetry:
    def __init__(self):
        pts = []
        ys = [9, 17, 25, 33, 41]
        for row, y in enumerate(ys):
            if row % 2 == 0:
                for x in (10, 20, 30, 40):
                    pts.append((x, y))
            else:
                for x in (5, 15, 25, 35, 45):
                    pts.append((x, y))
        pts.sort()
        assert len(pts) == NUM_MARKS
        self.red = pts
        self.blue = [(BOARD_S - y, x) for (x, y) in pts]

        red_idx = {p: i for i, p in enumerate(self.red)}
        blue_idx = {p: i for i, p in enumerate(self.blue)}

        iso_defs = [
            ("I",   lambda x, y: (x, y)),
            ("R",   lambda x, y: (BOARD_S - y, x)),
            ("R2",  lambda x, y: (BOARD_S - x, BOARD_S - y)),
            ("R3",  lambda x, y: (y, BOARD_S - x)),
            ("F",   lambda x, y: (BOARD_S - x, y)),
            ("RF",  lambda x, y: (BOARD_S - y, BOARD_S - x)),
            ("R2F", lambda x, y: (x, BOARD_S - y)),
            ("R3F", lambda x, y: (y, x)),
        ]

        self.group = []
        perms44 = []
        for name, fn in iso_defs:
            r0 = fn(*self.red[0])
            swaps = r0 in blue_idx
            assert swaps != (r0 in red_idx)
            img_r = []
            img_b = []
            for i in range(NUM_MARKS):
                pr = fn(*self.red[i])
                pb = fn(*self.blue[i])
                if swaps:
                    img_r.append(blue_idx[pr])
                    img_b.append(red_idx[pb])
                else:
                    img_r.append(red_idx[pr])
                    img_b.append(blue_idx[pb])
            assert len(set(img_r)) == NUM_MARKS and len(set(img_b)) == NUM_MARKS
            self.group.append((name, swaps, img_r, img_b))
            p44 = [img_r[i] + (NUM_MARKS if swaps else 0) for i in range(NUM_MARKS)] + [
                img_b[i] + (0 if swaps else NUM_MARKS) for i in range(NUM_MARKS)
            ]
            perms44.append(tuple(p44))

        # Verify group axioms on the 44 marks
        assert len(set(perms44)) == 8
        assert perms44[0] == tuple(range(44))
        p_set = set(perms44)
        for p1 in perms44:
            for p2 in perms44:
                comp = tuple(p1[p2[x]] for x in range(44))
                assert comp in p_set

        # Precompute all 231 masks and orbit representatives
        self.all_masks = sorted(
            FULL_MASK ^ (1 << u1) ^ (1 << u2)
            for u1 in range(NUM_MARKS)
            for u2 in range(u1 + 1, NUM_MARKS)
        )
        assert len(self.all_masks) == 231

        self.rep_stabilizers = {}
        census = Counter()
        for a in self.all_masks:
            for b in self.all_masks:
                cur = (a, b)
                imgs = [self.apply_mask_pair(g, a, b) for g in range(8)]
                if cur == min(imgs):
                    stab = [g for g, im in enumerate(imgs) if im == cur]
                    osz = len(set(imgs))
                    assert osz * len(stab) == 8
                    self.rep_stabilizers[cur] = stab
                    census[osz] += 1

        assert len(self.rep_stabilizers) == 6787
        assert census == {1: 3, 2: 11, 4: 212, 8: 6561}, f"Bad census: {census}"
        self.census = dict(sorted(census.items()))

    def apply_mask_pair(self, g: int, a: int, b: int):
        _, swaps, img_r, img_b = self.group[g]
        ia = 0
        ib = 0
        for i in range(NUM_MARKS):
            if (a >> i) & 1:
                ia |= 1 << img_r[i]
            if (b >> i) & 1:
                ib |= 1 << img_b[i]
        return (ib, ia) if swaps else (ia, ib)

    def apply_assignment(self, g: int, row):
        a, b, js = row[0], row[1], row[2:]
        _, swaps, img_r, img_b = self.group[g]
        reds = [i for i in range(NUM_MARKS) if (a >> i) & 1]
        assert len(reds) == NUM_TILES
        pairs = []
        for r_i, b_j in zip(reds, js):
            if swaps:
                pairs.append((img_b[b_j], img_r[r_i]))
            else:
                pairs.append((img_r[r_i], img_b[b_j]))
        pairs.sort()
        na = 0
        nb = 0
        njs = []
        for r_new, b_new in pairs:
            na |= 1 << r_new
            nb |= 1 << b_new
            njs.append(b_new)
        return (na, nb, *njs)


def parse_assignment_file(path: str, sym: Symmetry, strip_final_label: bool, label_name: str):
    """
    Parse rows of format:
      a_b j0 j1 ... j19 [label]
    Validates mask range, popcount == 20, representative status, and 20 distinct blue indices == blue mask.
    Reports duplicates before deduplication.
    """
    raw_count = 0
    dup_count = 0
    rows = set()
    masks_seen = set()

    with open(path, "r", encoding="utf-8") as f:
        for lineno, raw_line in enumerate(f, 1):
            line = raw_line.strip()
            if not line:
                continue
            parts = line.split()
            if strip_final_label and len(parts) == 22:
                # Strip only the final comparison label
                parts = parts[:21]
            if len(parts) != 21:
                raise ValueError(
                    f"[{label_name}] Line {lineno}: expected 21 tokens (or 22 with label), got {len(parts)}: {line!r}"
                )
            ab = parts[0].split("_")
            if len(ab) != 2:
                raise ValueError(f"[{label_name}] Line {lineno}: bad mask pair token {parts[0]!r}")
            a = int(ab[0])
            b = int(ab[1])
            js = tuple(int(x) for x in parts[1:])

            # Validate mask range and popcount
            if not (0 <= a <= FULL_MASK and 0 <= b <= FULL_MASK):
                raise ValueError(f"[{label_name}] Line {lineno}: mask out of range ({a}, {b})")
            if a.bit_count() != NUM_TILES or b.bit_count() != NUM_TILES:
                raise ValueError(
                    f"[{label_name}] Line {lineno}: mask popcount != 20 ({a.bit_count()}, {b.bit_count()})"
                )
            if (a, b) not in sym.rep_stabilizers:
                raise ValueError(f"[{label_name}] Line {lineno}: ({a}, {b}) is NOT an orbit representative!")

            # Validate 20 distinct blue indices whose bitmask == b
            if len(set(js)) != NUM_TILES:
                raise ValueError(f"[{label_name}] Line {lineno}: blue indices not distinct: {js}")
            b_check = 0
            for j in js:
                if not (0 <= j < NUM_MARKS):
                    raise ValueError(f"[{label_name}] Line {lineno}: blue index out of range: {j}")
                b_check |= 1 << j
            if b_check != b:
                raise ValueError(
                    f"[{label_name}] Line {lineno}: blue indices bitmask {b_check} != blue mask {b}"
                )

            row = (a, b, *js)
            raw_count += 1
            if row in rows:
                dup_count += 1
            else:
                rows.add(row)
                masks_seen.add((a, b))

    return {
        "raw_count": raw_count,
        "dup_count": dup_count,
        "unique_rows": rows,
        "distinct_mask_pairs": len(masks_seen),
    }


def compare_lists(lprime_path: str, ref_path: str, sym: Symmetry, expect_ref_8400: bool = True):
    lp_sha = sha256_file(lprime_path)
    ref_sha = sha256_file(ref_path)

    lp = parse_assignment_file(lprime_path, sym, strip_final_label=False, label_name="L'")
    ref = parse_assignment_file(ref_path, sym, strip_final_label=True, label_name="L")

    if expect_ref_8400:
        if len(ref["unique_rows"]) != 8400 or ref["distinct_mask_pairs"] != 3177:
            raise ValueError(
                f"Reference list L mismatch! Expected 8400 unique rows over 3177 mask pairs, "
                f"got {len(ref['unique_rows'])} over {ref['distinct_mask_pairs']}!"
            )

    # Expand stabilizer closure of L
    ref_closure = set(ref["unique_rows"])
    extra_images = set()
    for row in ref["unique_rows"]:
        a, b = row[0], row[1]
        for g in sym.rep_stabilizers[(a, b)]:
            img = sym.apply_assignment(g, row)
            assert (img[0], img[1]) == (a, b), "Stabilizer failed to fix mask pair!"
            if img not in ref["unique_rows"]:
                extra_images.add(img)
            ref_closure.add(img)

    uncovered = sorted(lp["unique_rows"] - ref_closure)
    l_minus_lp = sorted(ref["unique_rows"] - lp["unique_rows"])
    l_closure_minus_lp = sorted(ref_closure - lp["unique_rows"])
    lp_in_extra_stab = sorted(lp["unique_rows"] & extra_images)

    return {
        "lp_sha256": lp_sha,
        "ref_sha256": ref_sha,
        "lp": lp,
        "ref": ref,
        "extra_stabilizer_images": len(extra_images),
        "lp_in_extra_stab": lp_in_extra_stab,
        "uncovered": uncovered,
        "l_minus_lp": l_minus_lp,
        "l_closure_minus_lp": l_closure_minus_lp,
        "covered": len(uncovered) == 0,
    }


def format_row(row) -> str:
    return f"{row[0]}_{row[1]} " + " ".join(str(x) for x in row[2:])


def run_self_test():
    print("Running compare.py self-tests...")
    sym = Symmetry()
    print(f"  Symmetry & orbit census verified: 6787 reps, census={sym.census}")

    # Pick a representative with nontrivial stabilizer (size-1 orbit -> stabilizer size 8)
    size1_rep = next(k for k, v in sym.rep_stabilizers.items() if len(v) == 8)
    a, b = size1_rep
    reds = [i for i in range(NUM_MARKS) if (a >> i) & 1]
    blues = [i for i in range(NUM_MARKS) if (b >> i) & 1]

    # Create 2 distinct assignments for (a, b): one is identity order, one swaps first two blues
    row1 = (a, b, *blues)
    blues_swapped = list(blues)
    blues_swapped[0], blues_swapped[1] = blues_swapped[1], blues_swapped[0]
    row2 = (a, b, *blues_swapped)

    # Find a stabilizer image of row1 that is distinct from row1 (if any; otherwise try another permutation)
    stab_imgs_1 = {sym.apply_assignment(g, row1) for g in sym.rep_stabilizers[(a, b)]}
    stab_img_distinct = next((x for x in stab_imgs_1 if x != row1), None)
    if stab_img_distinct is None:
        # Use row2 instead
        stab_imgs_2 = {sym.apply_assignment(g, row2) for g in sym.rep_stabilizers[(a, b)]}
        stab_img_distinct = next(x for x in stab_imgs_2 if x != row2)
        base_row = row2
        other_row = row1
    else:
        base_row = row1
        other_row = row2
        assert other_row not in stab_imgs_1

    with tempfile.TemporaryDirectory() as td:
        ref_p = os.path.join(td, "ref.txt")
        lp_ok = os.path.join(td, "lp_ok.txt")
        lp_miss = os.path.join(td, "lp_miss.txt")
        lp_dup = os.path.join(td, "lp_dup.txt")
        lp_bad = os.path.join(td, "lp_bad.txt")

        # Reference has base_row (with a trailing label, like assignments.txt)
        with open(ref_p, "w") as f:
            f.write(format_row(base_row) + " OK_LABEL\n")

        # Test 1: L' contains base_row AND its distinct stabilizer image -> MUST BE COVERED!
        with open(lp_ok, "w") as f:
            f.write(format_row(base_row) + "\n")
            f.write(format_row(stab_img_distinct) + "\n")
        res1 = compare_lists(lp_ok, ref_p, sym, expect_ref_8400=False)
        assert res1["covered"] is True, "Stabilizer image should be covered!"
        assert len(res1["lp_in_extra_stab"]) == 1
        print("  [PASS] Stabilizer image recognized as covered")

        # Test 2: Deliberately omitted survivor (other_row in L', not in closure(L)) -> MUST DETECT!
        with open(lp_miss, "w") as f:
            f.write(format_row(base_row) + "\n")
            f.write(format_row(other_row) + "\n")
        res2 = compare_lists(lp_miss, ref_p, sym, expect_ref_8400=False)
        assert res2["covered"] is False, "Failed to detect deliberately omitted survivor!"
        assert res2["uncovered"] == [other_row], f"Wrong uncovered set: {res2['uncovered']}"
        print("  [PASS] Deliberately omitted survivor detected cleanly")

        # Test 3: Duplicate detection before deduplication
        with open(lp_dup, "w") as f:
            f.write(format_row(base_row) + "\n")
            f.write(format_row(base_row) + "\n")
        res3 = compare_lists(lp_dup, ref_p, sym, expect_ref_8400=False)
        assert res3["lp"]["raw_count"] == 2 and res3["lp"]["dup_count"] == 1
        assert len(res3["lp"]["unique_rows"]) == 1
        print("  [PASS] Duplicate row reported before deduplication")

        # Test 4: Invalid blue mask mismatch rejected
        bad_js = list(base_row[2:])
        bad_js[0] = (bad_js[0] + 1) % NUM_MARKS
        with open(lp_bad, "w") as f:
            f.write(f"{a}_{b} " + " ".join(str(x) for x in bad_js) + "\n")
        caught = False
        try:
            parse_assignment_file(lp_bad, sym, False, "bad")
        except ValueError:
            caught = True
        assert caught, "Failed to reject invalid blue indices!"
        print("  [PASS] Invalid blue index tuple rejected")

    print("ALL compare.py SELF-TESTS PASSED!")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lprime", help="Path to frozen L' assignments file")
    ap.add_argument("--ref", help="Path to reference L assignments.txt")
    ap.add_argument("--self-test", action="store_true", help="Run built-in comparison self-tests")
    ap.add_argument("--show-max", type=int, default=20, help="Max rows to print per set difference")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    if not args.lprime or not args.ref:
        ap.error("Provide both --lprime and --ref (or --self-test)")

    sym = Symmetry()
    res = compare_lists(args.lprime, args.ref, sym, expect_ref_8400=True)

    print("=== Assignment Coverage Comparison Report ===")
    print(f"Orbit census verified : 6787 reps {sym.census}")
    print(f"L' file               : {args.lprime}")
    print(f"L' SHA-256            : {res['lp_sha256']}")
    print(f"L' raw rows           : {res['lp']['raw_count']} (duplicates: {res['lp']['dup_count']})")
    print(f"L' unique rows        : {len(res['lp']['unique_rows'])} over {res['lp']['distinct_mask_pairs']} mask pairs")
    print(f"L  file               : {args.ref}")
    print(f"L  SHA-256            : {res['ref_sha256']}")
    print(f"L  raw rows           : {res['ref']['raw_count']} (duplicates: {res['ref']['dup_count']})")
    print(f"L  unique rows        : {len(res['ref']['unique_rows'])} over {res['ref']['distinct_mask_pairs']} mask pairs")
    print(f"Extra stabilizer imgs : {res['extra_stabilizer_images']} outside L (closure |L_bar| = {len(res['ref']['unique_rows']) + res['extra_stabilizer_images']})")
    print(f"L' rows in extra stab : {len(res['lp_in_extra_stab'])}")
    print(f"|L' \\ L_bar| (uncov.) : {len(res['uncovered'])}")
    print(f"|L \\ L'|              : {len(res['l_minus_lp'])}")
    print(f"|L_bar \\ L'|          : {len(res['l_closure_minus_lp'])}")
    print(f"FINAL RESULT          : {'COVERED (A <= L\' <= L_bar)' if res['covered'] else 'INCONCLUSIVE (uncovered rows remain)'}")

    if res["uncovered"]:
        print(f"\nFirst {min(len(res['uncovered']), args.show_max)} uncovered rows (L' \\ L_bar):")
        for r in res["uncovered"][: args.show_max]:
            print("  " + format_row(r))

    if res["l_minus_lp"]:
        print(f"\nFirst {min(len(res['l_minus_lp']), args.show_max)} rows in L \\ L':")
        for r in res["l_minus_lp"][: args.show_max]:
            print("  " + format_row(r))


if __name__ == "__main__":
    main()
