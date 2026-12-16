# Refinement of the 306-square packing

The search reduced the side by approximately 0.000000067106. This is a local change to an existing configuration. The final feasibility claim uses the rational certificate in the handoff. All coordinates in this directory with a .txt extension, except the license and row indices, are numerical search checkpoints. Each row contains a center and one angle in radians. Small overlaps in intermediate checkpoints are intentional.

## Short reconstruction

Use Python 3 with NumPy, SciPy and Clarabel in a writable copy of this directory. The tested package versions were 2.3.5, 1.17.0 and 0.11.1 respectively.

```bash
python3 rebuild.py
```

Starting from Evan Daniel’s original witness, subtract 0.0100 radians from the angle of square 40 and add 0.0017 radians to the angle of square 47. Number the data rows starting at one, excluding the comment and header. Leave every center unchanged at this stage. The perturbed arrangement has overlaps. Solve a sequence of quadratic programs that change the centers, angles and common side while enforcing linearized wall and separating-axis conditions. The program writes the numerical result to `recovered.txt`.

This replay reached 17.962897893542099 in a local run. Numerically, square 40 changes its alignment from square 22 to square 50. Square 47 moves away from square 42 and meets square 51. The largest change in angle is about 0.00939 radians. Different numerical libraries can affect the search path and last digits.

## How the move was found

The initial experiment rebuilt the elbow between the two tilted arms. It kept the outer ends and the background in place and removed Daniel’s squares 54 through 66. The order of the remaining squares appears in `preserved.txt`. The first 40 entries come from one tilted arm, the next 54 from the other arm and the remaining 199 from the background.

For a fixed number of squares and a given direction, a dynamic program keeps the greatest available space below a chain of tilted rows. Projecting each candidate row onto the separating direction gives the next allowable placement. The arm ends provide initial projections. The background rows and box walls bound the transverse shifts. The search combines two chains at a shared separating direction, admits some overlap, and ranks candidates by the remaining collision penalty.

The selected profile has three rows of lengths 2, 4 and 5 at about 19.36°, and a perpendicular row of length 2 with squares at about 17.44°. The search used center spacing 0.9919329815514174. The start appears in `seed.txt`. A limited-memory BFGS fit reduced the overlap penalty before the quadratic programs changed the contacts. The first refinement appears in `bridge.txt` and the final numerical iterate in `released.txt`. This longer route reached approximately 17.96289789354242. Comparing the resulting coordinates to the original by minimum-distance matching revealed the short two-angle reconstruction above.

## Optional replay of the original experiment

For the numerical continuation from the bridge checkpoint run the following.

```bash
python3 profile.py
```

For a complete numerical replay from the selected profile use GNU C++17 on Linux. The first program regenerates the thirteen selected positions. The second checks the profile, fits the arrangement and writes `replayed.txt`.

```bash
g++ -std=c++17 -Ofast -march=native -fPIC -shared cap.cpp -o cap.so
g++ -std=c++17 -Ofast -march=native -fPIC -shared faster.cpp -o faster.so
python3 choose.py
python3 profile.py --fit
```

The selected coordinates matched the saved seed exactly in a local test. The full fit and continuation reproduced `released.txt` byte for byte in that environment. These optional steps can take longer than the short reconstruction.

## Lineage

- [Francisco Couzo](https://github.com/jlevy/squares/issues/1243) supplied the earlier construction that informed Daniel’s search at 306.
- [Evan Daniel’s 13 December 2026 submission](https://github.com/jlevy/squares/issues/1243) provides the standing side 17.96289796064818884026321684209. The included [s306_1213.cert](https://github.com/evand/square-packing/blob/d9f827b14804c6d5a673d00d898c116389ceb789/search/packer/candidates/s306_1213.cert) is unchanged, with SHA-256 `2f10bf52be0f358a2ba71483ef8069a36a10e9fe486fc5a1c08088e303a8a3c7`. Retain `LICENSE-Evan-Daniel.txt` with this source and its derivatives.
- GPT 6.3 Astra developed the hinged-row search, numerical refinement and short reconstruction. The winning search used Daniel’s published coordinates. Kaggle supplied a smaller comparison score through a per-puzzle leaderboard snapshot.
