# Sources for the 636-square construction

The construction combines a 22-square corner, a 408-square block and two rectangular grids containing 126 and 80 squares. The new contribution is their combination and exact verification at 636. The two starting layouts have prior public sources.

| Part | Source and changes |
| --- | --- |
| 22-square corner | The corner pattern comes from the 493-square layout in [Alex Chilton’s starter kit v193](https://www.kaggle.com/datasets/alexchilton/squares-in-squares-starter-kit/versions/193). The construction rebuilds it with rational centers and rotations. [SquareMath](https://squaremath.org/cases/493.html) credits the underlying construction to Frits Göbel. |
| 408-square block | The 539-square seed comes from [goodpjw2008’s Union and Register Packings v179](https://www.kaggle.com/datasets/goodpjw2008/squares-in-squares-union-register-packings/versions/179), published 15 December 2026 at 18:59 UTC. Its [per-size register](https://www.kaggle.com/api/v1/datasets/download/goodpjw2008/squares-in-squares-union-register-packings/per_n.csv?datasetVersionNumber=179) credits [samanyu1808](https://www.kaggle.com/code/samanyu1808/sis-submit-v2-certified-search) for the layout and goodpjw2008 for further contact refinement. The construction uses a lower-left block of a further refined, rationalized 539-square witness, translated into the new container. |

## File and license notices

- [Chilton, best_current.csv](https://www.kaggle.com/api/v1/datasets/download/alexchilton/squares-in-squares-starter-kit/best_current.csv?datasetVersionNumber=193) has SHA-256 `df0af7095435f8c5ca6bf0df4230d97bb2ace680a0bd85cadb7ee08758699059`. Chilton lists “Other” and applies CC0 to his own code, with no blanket grant stated for the merged coordinates.
- [goodpjw2008, submission.csv](https://www.kaggle.com/api/v1/datasets/download/goodpjw2008/squares-in-squares-union-register-packings/submission.csv?datasetVersionNumber=179) has SHA-256 `161c6802e5afdf1901fb4a1498ef0a1f30c48e55002115e23504aaf6c8521945`. The dataset lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and retains upstream credits. Dataset version 179 corresponds to notebook version 186.

## Public comparison

On 15 December 2026 the [coordinate screen](Public-coordinate-screen-636.csv) covered 32 collections across 29 Kaggle datasets and 3 GitHub repositories. The 72 entries span 71 distinct file hashes. The screen held angles fixed, scaled center separations uniformly to first contact using the separating-axis test, and recomputed the larger corner span. The smallest adjusted side was approximately 25.72792206135792. These floating-point estimates cannot establish publication priority.

The [SquareMath comparison](https://squaremath.org/cases/636.html) is Göbel’s exact side 13 + 9√2. The new construction improves this by approximately 0.000499458. The [Kaggle snapshot](https://www.kaggle.com/code/inversion/squares-in-squares-per-puzzle-leaderboard?scriptVersionId=383219173) lists a smaller side of about 25.72020607749 for Cats and boxes 😼. This submission makes no leaderboard record claim.
