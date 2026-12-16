# Verify the decimal exports offline

From the archive root, run `python3 metric/intervals.py --self-test` with Python 3.10 or newer. It uses only the standard library. Removing `--self-test` skips the test cases. A successful run prints 12 results with upper bounds rounded toward positive infinity to 15 decimal places. Any failed check exits with an error.

The input values are the **original decimal strings** in `exact-decimals.csv` and `float-safe.csv`. Reading a file through a floating-point parser can change those values. The separate metric replay tests that import path.

The program reads centers and radian angles exactly as integers in units of 10⁻⁹⁶. It bounds sine and cosine by propagating outward-rounded integer endpoints through alternating Taylor terms. The first omitted term bounds the remaining tail. All angles are at most one radian in magnitude, so even pair differences have magnitude at most two.

For each pair, the program first tests separation on the horizontal or vertical axis. Otherwise it bounds the largest absolute center projection on the four square axes from below. At relative angle h, the sum of projected half-widths on any of these axes is (1 + |cos h| + |sin h|) / 2. The lower bound on a projection must reach the upper bound on that sum. There is no overlap tolerance. The negative tests include an overlap of 10⁻⁷⁵.

Upper and lower edges bound each coordinate span. Taking the larger span allows arbitrary translations, including the negative coordinates at 127 in `float-safe.csv`. Both exports must beat the prior first-contact and registered sides in `records.csv`. The 75-place export must also fit the stated 15-place ceiling for each rational certificate.
