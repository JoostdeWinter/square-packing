# Recent proof reports in The Squares Project

This note distinguishes the claims in the [issue list](https://github.com/jlevy/squares/issues) from the checks described by the project reviewers. It covers reports relevant to the 18 December 2026 comparison for $n<325$. I read the submissions and review records. The local computations in this package verify the new certificates. They do not reproduce every external review.

## Six deletions

[Joost de Winter, issue 1290](https://github.com/jlevy/squares/issues/1290) gives exact values with six deletions and a large table of other improvements. The [project review](https://github.com/jlevy/squares/pull/1296) checked all 817 table entries for consistency, independently covered side 10 and independently checked two of the 795 strict inequalities, at 106 and 326. The rest of the strict rows had varying support from the submitted logs. We compare against the full relevant part of that stronger table regardless of the review status of each number. None of its geometric coverage results is assumed.

[Hakan Karakuş, issue 1309](https://github.com/jlevy/squares/issues/1309) reports $s(75)=9$ and a uniform rectangle bound. With the smaller-side work of de Winter, these imply $s(k^2-6)=k$ for every integer $k\ge9$. In [review 1312](https://github.com/jlevy/squares/pull/1312) a separately written checker completed the finite side-nine cover. The review also describes which parts of the uniform result it replayed with the original programs. [Poojan Vachharajani, issue 1306](https://github.com/jlevy/squares/issues/1306) reports a Lean proof from $k=11$ onwards. See [review 1311](https://github.com/jlevy/squares/pull/1311) for the scope of the replay.

These results motivated the test of boards with **seven** deletions. In each of the new exact cases the data are only line masses. The argument for these individual sides is self-contained. It makes no claim about all larger grids.

## Small counts

The lower endpoint $5.74670$ in [issue 1314](https://github.com/jlevy/squares/issues/1314) for 28 lies below de Winter's $5.74678432803$. [Review 1316](https://github.com/jlevy/squares/pull/1316) could not check the attachment, and independently established the separate restriction on packings with at least 25 parallel tiles. The strict bound in our table uses the full range of angles and the earlier 28-square density, with a larger tested board.

At 38 the $6.580002039$ of [issue 1286](https://github.com/jlevy/squares/issues/1286) is also below the comparison value. At 19 the reported $4.883$ in [issue 1287](https://github.com/jlevy/squares/issues/1287) already exceeds the selected ledger entry, so we omit 19. We do not count the formalization reports on [11](https://github.com/jlevy/squares/issues/1297) and [18](https://github.com/jlevy/squares/issues/1293) as new targets.

The newer [issue 1318](https://github.com/jlevy/squares/issues/1318) and its follow-up concern upper bounds above 324. They do not affect the comparison.

## Interpretation

A positive gain compares two exact numerical endpoints. Some are very small. The improved lower bounds follow from the certificates irrespective of later changes to the public ledger. Please recheck priority and project status before quoting any result as a record.
