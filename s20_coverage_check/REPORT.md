# Assignment Coverage Verification Report for $s(20) = 5$ (`SPEC-v2.md`)

**Date:** 13 December 2026  
**Specification:** [SPEC-v2.md](https://github.com/JoostdeWinter/square-packing/blob/21e2d496f051464c87b14f15d418ebd6944ad23f/s20_enumeration_check/SPEC-v2.md) (Issue #1227)  
**Reference list $L$:** `assignments.txt` at commit `a01a436750ce728bb87e968eb0d0ee1996b48a68` (`8,400` rows over `3,177` mask pairs; SHA-256 `8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2`)  
**Project directory:** `C:\Users\Joost\.gemini\antigravity\scratch\s20_coverage_check`

---

## 1. Executive Summary & Exposure Disclosure

| Run | Exposure Status | Unresolved Branches | Survivors $|L'|$ | Mask Pairs | $|L' \setminus \overline{L}|$ (Uncovered) | $|L \setminus L'|$ | Verdict |
|---|---|---:|---:|---:|---:|---:|---|
| **`frozen_v1`** (pre-$L$ clean-room) | **None** (implemented, built, tested, run, and frozen strictly from `SPEC-v2.md` before retrieving $L$) | 0 | **10,898** | 5,468 | **3,341** | 843 | **INCONCLUSIVE** |
| **`followup_v2` Pass A** (disclosed post-$L$) | **Disclosed post-$L$** (retrieved `ref/assignments.txt` *only*; never inspected submission code, graphs, or other repo files; filter runs uniformly on `frozen_v1/L_prime.txt` without reading $L$) | 0 | **540** | 449 | **4** | 7,864 | INCONCLUSIVE (4 remain) |
| **`followup_v2` Final** (disclosed post-$L$) | Same as above (uniform pass on `followup_v2/L_prime_v2.txt`, `--depth 7 --budget 25`) | 0 | **393** | 329 | **0** | 8,007 | **COVERED ($A \subseteq L' \subseteq \overline{L}$)** |

> [!IMPORTANT]
> **Clean-room & freeze integrity (`SPEC-v2.md` §6):**
> 1. All artifacts in `frozen_v1/` (`L_prime.txt`, `rep_counts.csv`, `run.log`, `source_snapshot/`, `FREEZE_MANIFEST.txt`) were written and SHA-256 hashed **before** downloading `ref/assignments.txt`, and remain completely untouched.
> 2. Neither `frozen_v1` nor `followup_v2` ever accessed the submission's source code, exported graphs, or intermediate files.
> 3. After freezing `frozen_v1` and opening `ref/assignments.txt`, we verified that several uncovered rows in $L'_1 \setminus \overline{L}$ (e.g., `1048575_1835007`, `4177407_2064383`, `4177407_4194300`) admit **exact zero-clearance ($S = 5$) axis-aligned 20-tile packings** inside $[0, 5]^2$ satisfying all relaxed §3 premises. Thus no filter relaxing positive clearance to $S = 5$ can eliminate them. Adding a uniform, exact `__int128` **positive-clearance chord-length** filter (`src/chord_filter.hpp`, justified strictly by `SPEC-v2.md` §1) eliminates all 3,341 uncovered rows without ever reading $L$, establishing **$A \subseteq L'_{\text{v2\_final}} \subseteq \overline{L}$**.

---

## 2. Environment, Sources, Build & Run Commands

### Environment
- **OS:** `Microsoft Windows NT 10.0.26300.0` (x86_64)
- **Logical CPUs:** `16`
- **C++ compiler:** `g++.exe (MinGW-W64 x86_64-ucrt-posix-seh, built by Brecht Sanders, r3) 16.2.0` (zero external libraries; standard C++20 + `-pthread` only)
- **Python (independent verifier):** `Python 3.12.10` (standard library only)

### Source Files
- [geom.hpp](src/geom.hpp) — Exact scaled integer (`SCALE = 100000`) & `__int128` polygon, convex-hull, outer/inner half-plane clipping, Minkowski sum, and certified outer/inner simplification primitives.
- [marks_sym.hpp](src/marks_sym.hpp) — 44 mark coordinates, $D_4$ group constructed from coordinates with group-axiom self-checks, colour-swap handling, stabilizer groups, and 6,787-orbit enumeration.
- [bins.hpp](src/bins.hpp) — Exact rational Weierstrass bins $t = p/q \in [0, 1]$, certified inner core $K_{\text{int}}(b)$ and outer enclosure $U_{\text{int}}(b)$, inscribed 12-gon $K_{\text{disk}}$, Master-Lemma containment wedges, and exact homogeneous tile-frame $L_\infty$ nearest-mark forbidden regions (preserving all ties).
- [single_color.hpp](src/single_color.hpp) — Stage 1 single-colour solver across all 231 red masks with cross-tile core & disk-obstacle propagation and $90^\circ$ rotation reuse for blue masks.
- [matching.hpp](src/matching.hpp) — Bitset maximum bipartite matching ($N \le 32$) and Tarjan-SCC Dulmage–Mendelsohn dead-edge pruning.
- [pair_solver.hpp](src/pair_solver.hpp) — Stage 2 pair joining (cross-colour node pruning, edge refinement, back-propagation, Dulmage–Mendelsohn, pairwise edge conflicts & SAC matching probing) and Stage 3 exhaustive MRV + unit-propagation backtracking with coarse ($B = 16$) and fine ($B_{\text{fine}} = 64$) 20-tile leaf verification.
- [main.cpp](src/main.cpp) — Multi-threaded `frozen_v1` driver.
- [tests.cpp](src/tests.cpp) — C++ unit & end-to-end witness test suite for `frozen_v1`.
- [compare.py](scripts/compare.py) — Independent Python symmetry builder, input validator, stabilizer-closure comparator, and self-test suite.
- [chord_filter.hpp](src/chord_filter.hpp) — *(Post-$L$ `followup_v2`)* Exact `__int128` rational positive-clearance chord-length lower bounds, bin/strip pruning, and exhaustive closed bisection.
- [followup_v2.cpp](src/followup_v2.cpp) — *(Post-$L$ `followup_v2`)* Multi-threaded uniform driver taking an input $L'$ file (never reading $L$).
- [tests_v2.cpp](src/tests_v2.cpp) — *(Post-$L$ `followup_v2`)* Dense soundness & $S = 5.01$ positive-clearance witness test suite.

### Build & Run Commands
All commands run from `C:\Users\Joost\.gemini\antigravity\scratch\s20_coverage_check` (zero warnings):

```powershell
# 1. Build and test frozen_v1
g++ -O3 -std=c++20 -Wall -Wextra -pthread -I src src/main.cpp -o s20_solver.exe
g++ -O3 -std=c++20 -Wall -Wextra -I src src/tests.cpp -o tests.exe
.\tests.exe
python scripts/compare.py --self-test

# 2. Run clean-room frozen_v1 (frozen BEFORE retrieving ref/assignments.txt)
.\s20_solver.exe --bins 16 --fine-bins 64 --threads 16 `
  --out-assignments frozen_v1/L_prime.txt `
  --out-counts frozen_v1/rep_counts.csv `
  --out-log frozen_v1/run.log

# 3. Compare frozen_v1 against ref/assignments.txt
python scripts/compare.py --lprime frozen_v1/L_prime.txt --ref ref/assignments.txt

# 4. Build, test, and run disclosed post-L followup_v2
g++ -O3 -std=c++20 -Wall -Wextra -I src src/tests_v2.cpp -o tests_v2.exe
.\tests_v2.exe
g++ -O3 -std=c++20 -Wall -Wextra -pthread -I src src/followup_v2.cpp -o followup_v2.exe

.\followup_v2.exe --in frozen_v1/L_prime.txt `
  --out-assignments followup_v2/L_prime_v2.txt `
  --out-counts followup_v2/rep_counts_v2.csv `
  --out-log followup_v2/run_v2.log --depth 4 --budget 6 --threads 16

.\followup_v2.exe --in followup_v2/L_prime_v2.txt `
  --out-assignments followup_v2/L_prime_v2_final.txt `
  --out-counts followup_v2/rep_counts_v2_final.csv `
  --out-log followup_v2/run_v2_final.log --depth 7 --budget 25 --progress 50 --threads 16

# 5. Final coverage comparison
python scripts/compare.py --lprime followup_v2/L_prime_v2_final.txt --ref ref/assignments.txt --show-max 50
```

---

## 3. SHA-256 Digests

Full manifests are recorded in [FREEZE_MANIFEST.txt](frozen_v1/FREEZE_MANIFEST.txt) (pre-$L$) and [MANIFEST_V2.txt](followup_v2/MANIFEST_V2.txt) (post-$L$). Key digests:

| File | Bytes | SHA-256 |
|---|---:|---|
| [frozen_v1/L_prime.txt](frozen_v1/L_prime.txt) | 738,728 | `b06473fa0b5e00c7b43ce9dafad7d117822fe56d9a6be01ff2ebd96524b1a04e` |
| [frozen_v1/rep_counts.csv](frozen_v1/rep_counts.csv) | 324,772 | `29092b0ea9245c0ec3cc4b68dced08e7bafc406ddff6e491fd36385a2a5b2363` |
| [frozen_v1/run.log](frozen_v1/run.log) | 870 | `3b1ae935efb77c4230f44219625f38ba7e6982fea06c15e6428dff9b9b639def` |
| [ref/assignments.txt](ref/assignments.txt) | 577,299 | `8880b7655d9bcb84940789d47edba7ba2e21d61df5d4716810f390734fb117a2` |
| [followup_v2/L_prime_v2.txt](followup_v2/L_prime_v2.txt) | 36,614 | `59c8d183e24bb2ced5c3d7803f177672a56059215d396ca735e14a8eb181cd49` |
| [followup_v2/L_prime_v2_final.txt](followup_v2/L_prime_v2_final.txt) | 26,661 | `0ac88ff7fb472b121ac0b8452ea2f21db072ddb6a4a3e20347a322ccf65f470a` |
| [followup_v2/rep_counts_v2_final.csv](followup_v2/rep_counts_v2_final.csv) | 188,992 | `a37ce06b31644325997bc1bc9ebb70b37cbeda1d934a99c851bf9011808f1855` |
| [followup_v2/run_v2_final.log](followup_v2/run_v2_final.log) | 695 | `22b8a8cf70364854858878dc1190a3453723578dbeb17374aa3a8609889d56f4` |
| [src/chord_filter.hpp](src/chord_filter.hpp) | 20,945 | `3cbda07e2eb7200c335e6d0964b5365a81ecd7c8f0926494c26695fc919602fa` |
| [src/followup_v2.cpp](src/followup_v2.cpp) | 9,148 | `f97da9ac56768c31d5a4b047fa8cb67abaffee6984c68181f335fc4ba5db63d7` |
| [scripts/compare.py](scripts/compare.py) | 16,253 | `c28b7424cc47a1da38fcdbc903fa2a972e3870dfd34cadda8baeab34cf9170c8` |

---

## 4. Soundness Arguments for Every Rejection Rule & Exhaustive Traversal

Every geometric predicate and rounding direction uses exact `int64_t` / `__int128` arithmetic with overflow assertions (`check_abort`). Floating point is never used to decide exclusions.

1. **Orientation Discretization (`bins.hpp`):**
   - Modulo $90^\circ$, every tile orientation is parameterized by $t = \tan(\theta/2) \in [0, 1]$, partitioned into $B$ closed intervals $I_b = [p_0/q, p_1/q]$ covering $[0, 1]$ with shared endpoints (including $t = 0$ and $t = 1$).
   - The tangent-intersection triangle $\triangle(u(t_0), u(t_1), u_{\text{tan}})$ encloses the unit-circle arc $\{u(t) : t \in I_b\}$. From this we construct:
     - **Certified inner core $K_{\text{int}}(b) \subseteq \bigcap_{t \in I_b} Q(t)$** (centrally & $90^\circ$-symmetric integer 12-gon, rounded strictly inward and self-verified against all four half-spaces at $t_0, t_1, u_{\text{tan}}$).
     - **Certified outer enclosure $U_{\text{int}}(b) \supseteq \bigcup_{t \in I_b} Q(t)$** (integer 12-gon containing every vertex of $Q(t)$ for all $t \in I_b$).
     - **Certified inscribed disk polygon $K_{\text{disk}} \subseteq B(0, 1/2)$** (regular 12-gon rounded strictly inward so every vertex satisfies $x^2 + y^2 \le (1/2)^2$).
2. **Outer Centre Enclosures $D_i(b)$ & Inner Guaranteed Cores $H_i$ (`geom.hpp`, `bins.hpp`):**
   - **Board containment:** For any $t \in I_b$, tile $c + Q(t) \subseteq [0, 5]^2$ implies $c \in [m_b, 5 - m_b]^2$, where $m_b = \frac{1}{2}\min_{t \in I_b}(\cos\theta + \sin\theta) = \frac{1}{2}\min(c_0+s_0, c_1+s_1)$ (exact floor).
   - **Assigned mark containment:** $p \in c + Q(t) \implies c \in p - Q(t) \subseteq p + U_{\text{int}}(b)$ (plus exact linear wedge constraints over $\triangle(u_0, u_1, u_{\text{tan}})$).
   - **Exact tile-frame $L_\infty$ nearest-mark inequalities (ties preserved):** For any competitor mark $m \ne p$, $m$ is strictly closer than $p$ in tile-frame $L_\infty$ throughout $I_b$ iff every ray of the arc cone lies in the strict open sector/diagonal region where $\|m - c\|_\infty^{(t)} < \|p - c\|_\infty^{(t)}$. Only the **open** forbidden region (verified over all extreme rays of $I_b$) is subtracted via `subtract_convex_outer`, so every exact tie point remains inside $D_i(b)$.
   - **Guaranteed tile cores $H_i$:** Initialized at the assigned mark ($H_i \subseteq T_i$). Because $Q(t)$ and $K_{\text{int}}(b)$ are convex, if $c \in D_i(b)$ then $\bigcap_{v \in \text{vert}(D_i(b))} (v + K_{\text{int}}(b)) \subseteq T_i$ throughout bin $b$ (`halfplanes_to_inner_int_poly`, strictly inward-rounded and self-verified). Intersecting across all live bins yields an unconditional guaranteed core merged into $H_i$ by convex hull (`SPEC-v2.md` §5.2).
   - **Cross-tile exclusion:** For distinct tiles $i \ne j$, positive clearance forbids $T_i \cap T_j \ne \emptyset$:
     - If $H_i \cap H_j \ne \emptyset$, immediate contradiction.
     - If $c_i \in H_j + K_{\text{int}}(b)$ (centrally symmetric), then $(c_i + K_{\text{int}}(b)) \cap H_j \ne \emptyset$, contradicting disjointness. Subtracting the open interior of $H_j + K_{\text{int}}(b)$ is sound.
     - Similarly, every tile contains $c_j + K_{\text{disk}}$, so $c_i \notin \text{int}(D_{\text{all},j} \text{-core} + \dots)$ — specifically, our `disk_obs` uses the certified inner intersection core $\bigcap_{v \in D_{\text{all},j}} (v + K_{\text{disk}})$, which lies inside $T_j$ unconditionally, plus per-bin disjunctive core intersections (`subtract_bin_disjunctive`) when enabled.
   - **Outer/inner rounding invariants:** Every outer clipping/simplification (`intersect_polys_outer`, `clip_poly_halfplane_outer`, `subtract_convex_outer`, `simplify_outer_poly`) preserves containment of the exact set; every inner polygon (`halfplanes_to_inner_int_poly`, `simplify_inner_poly`) is verified to lie inside its parent.
3. **Stage 1 $90^\circ$ Reuse & Stage 2 Pair Joining (`single_color.hpp`, `pair_solver.hpp`, `matching.hpp`):**
   - Blue marks are the exact $90^\circ$ rotation $(x, y) \mapsto (5 - y, x)$ of red marks, which preserves unit squares modulo $90^\circ$ and maps orientation bins identically (`rotate90_profile`). Stage 2 mutates only local copies of single-colour profiles.
   - An edge $(i, j)$ is retained unless its $H_0 = \text{conv}(H_{R,i} \cup H_{B,j})$ meets another unconditional core, its span exceeds $\sqrt{2}$ or fails `poly_fits_bin`, or every bin $D_{R,i}(b) \cap D_{B,j}(b)$ becomes empty.
   - **Dulmage–Mendelsohn pruning (`matching.hpp`):** Exact Tarjan SCC decomposition of the residual orientation graph removes only edges that belong to **no** perfect matching of the 20-vertex bipartite graph.
   - **Back-propagation & SAC probing:** Unconditional node domains $D_{R,i}(b)$ are tightened only by the convex hull over **all** live incident edges; unconditional node cores $H_{R,i}$ are enlarged only by the intersection of edge cores over **all** live incident edges. Two edges $(i_1, j_1), (i_2, j_2)$ are marked incompatible only if their cores intersect or one's guaranteed core/disk obstacle empties all bins of the other; an edge is removed by SAC only if the remaining 19-vertex compatibility graph has no perfect matching.
4. **Stage 3 Exhaustive Backtracking (`pair_solver.hpp`):**
   - Branches on the unmatched red or blue vertex with minimum remaining degree (unit propagation when degree $= 1$), trying **every** remaining compatible partner and pruning only when a vertex has degree $0$ or `has_perfect_matching_sub` certifies no completion exists.
   - Every complete 20-tile matching leaf is verified at $B = 16$ and refined to $B_{\text{fine}} = 64$ (each coarse bin split into 4 exact sub-bins covering the exact same $[0, 1]$ interval). Zero branches or bins are ever abandoned or timed out (`0 unresolved`).
5. **Post-$L$ Positive-Clearance Chord-Length Filter (`chord_filter.hpp`, `followup_v2`):**
   - **Positive-clearance chord theorem (`SPEC-v2.md` §1):** For 20 pairwise-disjoint closed unit squares strictly inside $(0, 5)^2$, their intersections with any horizontal line $y = y_0 \in (0, 5)$ (or vertical line $x = x_0 \in (0, 5)$) are pairwise-disjoint closed intervals strictly inside $(0, 5)$, so $\sum_{i=0}^{19} \text{len}(T_i \cap \{y = y_0\}) < 5$.
   - For a unit square at centre $c$ and orientation $t \in [0, 1]$ ($\cos\theta = \frac{1-t^2}{1+t^2}, \sin\theta = \frac{2t}{1+t^2}$) at distance $d = |c_y - y_0|$ from $y = y_0$, the exact chord length is $1/\max(c, s)$ if $d \le |c - s|/2$ and $\max(0, (\frac{c+s}{2} - d)/(cs))$ otherwise.
   - Because $c + s$ is concave in $\theta \in [0, \pi/2]$ and $cs = \frac{1}{2}\sin(2\theta)$ is monotone on each side of $\theta = \pi/4$ ($t = \sqrt{2}-1$, tested exactly via $p^2 + 2pq - q^2 \le 0$), over any closed bin $I_b$ and convex outer enclosure $D_i(b)$ with $d_{\max} = \max(|D.\text{min}_y - y_0|, |D.\text{max}_y - y_0|)$:
     $$L(|c_y - y_0|, t) \ge \min\!\left(M_{\text{flat}}(b),\; \max\!\left(0,\; \frac{\frac{1}{2}\min(c_0+s_0, c_1+s_1) - d_{\max}}{\max_{t \in I_b}(cs)}\right)\right)$$
     computed strictly with `__int128` floor division (scaled by `CHORD_SCALE = 1,000,000`, with $> 10^{15}$ overflow headroom).
   - **Contradiction & pruning:** If $\sum_i \min_b L_{\min}(i, b; y_0) \ge 5$, the assignment is certified infeasible. If $\text{slack}_i = 5 - \sum_{j \ne i} m_j$, any bin $b$ of tile $i$ with $L_{\min}(i, b; y_0) \ge \text{slack}_i$ is provably impossible and deleted; any closed strip $|c_y - y_0| \le d_{\text{forb}}(b, \text{slack}_i)$ forcing chord $\ge \text{slack}_i$ is clipped from $D_i(b)$ when $D_i(b)$ overlaps one side.
   - **Exhaustive bounded bisection:** Splits either partition a tile's live bin set into two halves whose union is all live bins, or clip $D_i$ by two **closed** half-planes $c \le m$ and $c \ge m$ (boundary included in both). An assignment is rejected **only** if both branches are certified infeasible; hitting the depth or split budget always retains the assignment as surviving.

---

## 5. Orbit Census, Stage Counts, Timing & Comparison Results

### Orbit Census (Verified Independently in C++ and Python)
- Ordered mask pairs: $\binom{22}{2}^2 = 231^2 = \mathbf{53,361}$
- $D_4$-orbit representatives: **6,787**
  - Orbit size 1 (stabilizer size 8): **3**
  - Orbit size 2 (stabilizer size 4): **11**
  - Orbit size 4 (stabilizer size 2): **212**
  - Orbit size 8 (stabilizer size 1): **6,561**
  - Check: $3(1) + 11(2) + 212(4) + 6561(8) = 53,361$.

### Stage-by-Stage Counts & Timing

#### A. Clean-Room Frozen Run (`frozen_v1`, 16 threads)
- **Stage 1 (single-colour preprocessing):** `231 / 231` red masks feasible (`init`: `0.155 s` wall / `0.141 s` CPU; `stage1`: `5.522 s` wall / `37.750 s` CPU).
- **Stage 2 + 3 (6,787 representatives):**
  - Killed in Stage 1: `0`
  - Killed by initial bipartite matching / DM: `189`
  - Killed by Stage 2 pair propagation / SAC: `332`
  - Entering Stage 3 backtracking search: `6,266`
    - Killed during search (0 survivors): `798`
    - Representatives with $\ge 1$ survivor: `5,468` (0-survivor reps total: `1,319`; max survivors in one rep: `11`)
  - Backtracking nodes: `4,025,874`; complete-matching leaves reached: `804,015` (`788,848` killed coarse $B=16$, `4,269` killed fine $B_{\text{fine}}=64$)
  - **Total survivors $|L'_1|$:** **`10,898`** (0 duplicates, 0 unresolved branches/bins)
  - Timing (`stage23` + `io`): `1729.32 s` wall (`12428.41 s` CPU); **Total:** **`1735.00 s` wall (28.9 min) / `12466.30 s` CPU**.
  - Per-representative counts (all 6,787 reps including 0-survivor reps): [frozen_v1/rep_counts.csv](frozen_v1/rep_counts.csv).

#### B. Disclosed Post-$L$ Follow-Up (`followup_v2`, 16 threads)
- **Pass A (`--depth 4 --budget 6`, input `frozen_v1/L_prime.txt` = 10,898 rows):**
  - Killed Pass 1 (`prop64`): `1`; Pass 2 (`chord64`): `9,441`; Pass 3 (`disj+chord`): `496`; Pass 4 (`branch64`): `420`.
  - **Survivors:** `540` rows over `449` mask pairs (`0` unresolved outside surviving rows).
  - Timing: **`982.74 s` wall (16.4 min) / `7726.70 s` CPU** (`init`: `0.116 s` wall).
- **Pass B (`--depth 7 --budget 25`, input `followup_v2/L_prime_v2.txt` = 540 rows):**
  - Killed Pass 4 (`branch64`): `147`.
  - **Final Survivors $|L'_{\text{v2\_final}}|$:** **`393`** rows over `329` mask pairs (`0` duplicates, `0` unresolved outside surviving rows).
  - Timing: **`611.56 s` wall (10.2 min) / `4485.81 s` CPU** (`init`: `0.139 s` wall).
  - Per-representative counts (all 6,787 reps): [followup_v2/rep_counts_v2_final.csv](followup_v2/rep_counts_v2_final.csv).

### Comparison Against Reference List $L$ & Audit of Set Differences
- Reference list [ref/assignments.txt](ref/assignments.txt): `8,400` unique rows (`0` duplicates before deduplication) over `3,177` distinct mask pairs (trailing labels `{'2': 7806, '1': 506, '0': 88}` stripped only during parsing); every row validated for mask range, popcount 20, representative status, and exact blue-mask match.
- Stabilizer closure $\overline{L}$: **9** additional distinct stabilizer images outside $L$ (matching `SPEC-v2.md` §6), giving $|\overline{L}| = 8,409$.
- **`frozen_v1` comparison** ([comparison_v1.txt](frozen_v1/comparison_v1.txt)):
  - $|L'_1 \setminus \overline{L}| = \mathbf{3,341}$ (`215` on $L$'s 3,177 masks; `3,126` on 2,345 non-$L$ masks; `0` in the 9 extra stabilizer images). Result: **`INCONCLUSIVE`**.
  - $|L \setminus L'_1| = \mathbf{843}$ ($|\overline{L} \setminus L'_1| = 852$).
  - **100% Audit of $L \setminus L'_1$ (all 843 rows):** Tested every single one of the 843 rows from scratch (no Stage 1/2 cache) under exact 20-tile propagation: `841 / 843` fail directly at $B = 64$ (`disj=false`), and the remaining `2 / 843` (`1966079_3129343`, `3923967_4191231`) fail directly at both $B = 64$ (`disj=true`) and $B = 128$ (`disj=false`). Zero over-pruning or indexing errors.
- **`followup_v2` Final comparison** ([comparison_v2_final.txt](followup_v2/comparison_v2_final.txt)):
  - $|L'_{\text{v2\_final}} \setminus \overline{L}| = \mathbf{0}$ (`0` in the 9 extra stabilizer images).
  - $|L \setminus L'_{\text{v2\_final}}| = \mathbf{8,007}$ ($|\overline{L} \setminus L'_{\text{v2\_final}}| = 8,016$) — eliminated by the sound positive-clearance chord-length theorem (expected since $s(20) = 5$ leaves no positive-clearance packing).
  - **Final Inclusion Result:** **`COVERED (A <= L' <= L_bar)`**.

---

## 6. Verification Tests (`SPEC-v2.md` §7)

All three independent test suites passed completely:

1. **C++ Core Suite (`tests.exe`)**:
   - **Geometry primitives:** convex hull, degenerate point/segment touching intersections, Minkowski sum vs brute force, outer/inner simplification containment invariants, boundary preservation under open forbidden-region subtraction.
   - **Symmetry, colour swaps & stabilizers:** group axioms on 44 marks, 4 colour-swapping isometries, exact 6,787-orbit census, stabilizer transport.
   - **Ties & boundary orientations:** `2,640` valid placements tested across $t = 0$, $t = 1$, and all bin boundaries, including **`15` exact tile-frame $L_\infty$ nearest-mark ties** — 100% survived.
   - **Small matching vs brute force:** Dulmage–Mendelsohn pruning and pairwise-conflict MRV backtracking matched brute-force enumeration with 100% accuracy across **120 random bipartite graphs** ($N = 5, 6, 7$).
   - **End-to-end concrete 20-tile packings:** Two concrete $S = 5$ brick-wall packings (with exact ties) on reps `3931903_3932151` and `3932151_4185855` both survived full Stage 1 + Stage 2 + Stage 3 + `fine64` (each as the sole survivor of its rep).
2. **C++ Positive-Clearance Chord Suite (`tests_v2.exe`)**:
   - **82,764 dense lower-bound checks** across all 64 bins (including $t = 0$, $t = \sqrt{2}-1$, $t = 1$, and bin endpoints): `0` violations of `exact_min_chord_bin <= true_chord(d, t)`.
   - **4,022 dense forbidden-strip checks**: `0` violations of `true_chord(d_forb, t) >= slack`.
   - **Positive-clearance vs zero-clearance witness:** Exact $S = 5.00$ packing `1048575_1835007` is rejected at Stage 2 under $S = 5.00$, while the same placement under a slightly larger board $S = 5.01$ (positive clearance) **survives** both `chord_propagate_and_kill` and `chord_branch_and_kill`.
3. **Independent Python Comparator Suite (`compare.py --self-test`)**:
   - Independently rebuilt marks, $D_4$ group, and 6,787-orbit census (`{1: 3, 2: 11, 4: 212, 8: 6561}`).
   - Verified stabilizer-image coverage recognition, **deliberately omitted survivor detection**, duplicate reporting before deduplication, and invalid blue-mask tuple rejection.

---

## 7. Statement of Scope

This verification checks **assignment coverage only** ($A \subseteq \overline{L}$): conditional on the mathematical premises stated in `SPEC-v2.md` §1–§3 and the soundness of our exact-arithmetic implementation, every assignment that could arise from a hypothetical 20-unit-square packing inside a board of side $S < 5$ (after §4 symmetry reduction) is covered by the published 8,400-row list $L$ up to its 9 stabilizer images. This check **does not** validate the submission's subsequent geometric eliminations of the rows in $L$, does not verify the §3 marking premises themselves, and does not establish the theorem $s(20) = 5$ on its own.
