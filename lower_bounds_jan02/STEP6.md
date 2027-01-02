# Step 6 for these tables

Step 6 of [PROOF.md](../s58_proof/PROOF.md) treats tiles that are almost parallel to the board. Its text uses that all positions in the table are multiples of 1/20. In the tables of this folder they are multiples of 1/1024. This page replaces the two sentences of Step 6 that depend on it. All other steps stay as they are. The notation is that of PROOF.md. S is the side of the board.

## The numbers g and ε

A number a in [1/2, S/2] is **critical** if a = 1/2, if a = S/2, or if a − 1/2 or a + 1/2 is a height or an end of a piece in the table or the mirror image of one. Let g be the smallest distance between two different critical numbers. The program computes g from the table. In the 14 tables g lies between 2/1024 and 16/1024.

Let ε be the largest of the numbers 1/128, 1/256, 1/512, 1/1024, 1/2048 and 1/4096 with 4ε ≤ g. If there is none, the program stops.

## The ranges of x and y

Let R be half the width of the tile, so R ≥ 1/2. Every coordinate lies between R and S/2. For a slope t, a coordinate is **near** a critical number a if it lies in [a − 2t, a + 2t]. Otherwise it lies between a + 2t and a′ − 2t for two neighbouring critical numbers a < a′. So every coordinate belongs to one of these ranges. At the wall the first range starts on a line that lies between 1/2 and R.

* **Slopes up to ε.** A range of slopes (0, t₁] with t₁ ≤ ε is treated as in Step 6. Because 4t₁ ≤ g, the ranges around neighbouring critical numbers do not overlap. Next to the wall these slopes are cut into short ranges, as in Step 6, and those that do not start at 0 are treated as in Step 5.
* **Slopes from ε to 1/128.** They are cut into short ranges that do not start at 0. Each of these is treated as in Step 5, where the program tests the condition |d| ≤ R and takes nothing for granted. Where a + 2t and a′ − 2t can cross in a range from t₀ to t₁, the program uses the fixed interval from a + 2t₀ to a′ − 2t₀, which contains all coordinates between them. If that interval is empty, the ranges around a and a′ already cover everything.

## The lines that meet the tile

In the range (0, t₁] with t₁ ≤ ε, Step 6 uses that certain lines meet the tile for every slope of the range. Let h be the position of a line, which is a height of the table or the mirror image of one, and let Y₀ be the coordinate of the centre of the tile. A line with |h − Y₀| ≤ 1/2 meets the tile, because 1/2 ≤ R.

**Lemma 4.** Let Y₀ be near the critical number a, and let |h − a| < 1/2. Then |h − Y₀| ≤ 1/2.

*Proof.* Note that |Y₀ − a| ≤ 2t₁ ≤ g/2. Suppose that h − 1/2 > Y₀. Then h − 1/2 > 1/2, because Y₀ ≥ 1/2. Also h − 1/2 < a ≤ S/2. So h − 1/2 is a critical number below a, and therefore h − 1/2 ≤ a − g < Y₀. This is a contradiction. Suppose that h + 1/2 < Y₀. Then h + 1/2 < S/2, because Y₀ ≤ S/2. Also h + 1/2 > a ≥ 1/2. So h + 1/2 is a critical number above a, and therefore h + 1/2 ≥ a + g > Y₀. This is a contradiction too. ∎

A line with |h − a| = 1/2 is the first case of Step 6, and its text there does not change.

**Lemma 5.** Let a < a′ be neighbouring critical numbers, and let |h − y| ≤ 1/2 for some y with a < y < a′. Then |h − Y₀| ≤ 1/2 for every Y₀ in [a, a′].

*Proof.* Suppose that h − 1/2 > a. Then a < h − 1/2 ≤ y < a′, so h − 1/2 is a critical number between two neighbours, which is impossible. So h − 1/2 ≤ a. In the same way h + 1/2 ≥ a′. ∎

The program applies Lemma 5 to a box. At t = 0 the box covers an interval of coordinates in [a, a′]. The program uses the line if |h − y| ≤ 1/2 at both ends of this interval, with an allowance of 4 units of 2⁻⁴⁰. The error of a computed coordinate is below 4 units. The interval has a length of at least 2⁻²⁸ g, which is at least 8 units for g ≥ 2/1024. So h − 1/2 is less than 8 units above the lower end and therefore below the upper end, which is at most a′. As in the proof of Lemma 5, h − 1/2 ≤ a follows. The other side is the same.

## Credit

The review of [issue 1550](https://github.com/jlevy/squares/issues/1550) in SquareMath pointed out that the text of Step 6 does not cover tables of this kind. It gave an argument for both facts and checked them separately for the 15 tables of [lower_bounds_jan01](../lower_bounds_jan01/), which use the same program. The text and the lemmas above also apply to those tables.
