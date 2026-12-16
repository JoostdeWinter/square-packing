# Two intermediate moves

These scripts connect the simple geometric recipes to the higher-precision search. Run them in a writable folder using the dependencies from the [methods overview](../README.md).

## n = 127

```sh
python3 from127.py
```

This runs the geometric reconstruction of the tilted band, refines it to a side near 11.79820427448, applies the angle constraint and compares the resulting seed to [the saved input](../../replay/seeds/127.txt). The centers of squares 92 and 93 in zero-based order remain free. Their angles share one variable for up to nine steps. After releasing it, continue the fit without that restriction. The reference run reproduced the input byte for byte.

For only the alignment step, run `python3 contact127.py`. It reads the intermediate `start127.txt` and writes `aligned127.txt`. The subsequent run of `python3 ../../replay/run.py 127` always reads the saved seed.

## n = 271

```sh
python3 pivot271.py
```

This starts from the first pinwheel trial in `start271.txt`. The second fit rotates and shifts two corner squares. It produced a numerical span around 16.94550278045 in the test environment. `pivot271.txt` is a trial and can have very small overlaps. Use the [271 construction notes](../271/Construction.md) to start even earlier. The full refinement uses the related trial from the original search, saved as [271.txt](../../replay/seeds/271.txt).
