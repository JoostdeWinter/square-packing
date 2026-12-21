# Packings of 548 and 693 squares at the Kaggle level

Each subfolder holds an exactly certified packing whose side is below the current Squares Project value and below the best public coordinates found for that count. On the Kaggle "Squares in Squares" per-puzzle leaderboard ([version 385476668](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=385476668)), each side is within 2 × 10⁻¹² of the best printed score. These are numerical ties, and the teams named below reached them first. Their coordinates are not public.

| n | New side (rounded upward at 12 places) | Squares Project value, 21 December 2026 | Below it by | Beyond the best public coordinates | Kaggle team with the same score |
|---|---|---|---|---|---|
| 548 | 23.870793243329 | 23.87144639767436 | 0.00065315 | 0.000000077 | Electric Weasle |
| 693 | 26.792544383367 | 26.79319868254430 | 0.00065430 | 0.00000056 | Max Gridnev |

Both packings are small refinements of public packings in goodpjw2008's [Squares in Squares Union and Register Packings](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/234), version 234 (CC BY 4.0). For 548 the register credits Malyshev Danil and dennis6886, for 693 jazivxt, JoeGun (jonathan1506) and venkateshwar jambula, in both cases with contact polishing by goodpjw2008. Nearly all of the reduction below the Squares Project value is their work.

The search and the certificates were produced with GPT-6.3 Astra (OpenAI) under the direction of Joost de Winter. The search code adapts code by Evan Daniel. No optimality or priority claim is made.

Start with each subfolder's README. Run `python3 verify.py` inside a subfolder for an offline exact check of every square pair. Each subfolder also records a run of the Squares Project verifier.

## Figures

Tilted squares are orange and upright squares are blue. Click a figure to enlarge it.

<a href="n548/n548.png"><img src="n548/n548.png" alt="Packing of 548 squares" width="280"></a>
<a href="n693/n693.png"><img src="n693/n693.png" alt="Packing of 693 squares" width="280"></a>
