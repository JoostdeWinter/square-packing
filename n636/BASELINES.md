# Sources of the SquareMath comparison packings

The table describes the upper bounds listed on 15 December 2026. Each side is the exact value in the linked witness. The files were checked against the [SquareMath manifest](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/manifest.json) by SHA-256. These credits describe the earlier bounds used for comparison. The starting files for the new searches are credited separately.

| Case | Earlier side and witness | Source used by SquareMath | Source credited in Evan Daniel’s catalogue |
| ---: | ---: | --- | --- |
| [636](https://squaremath.org/cases/636.html) | [13 + 9√2](https://storage.googleapis.com/squaremath-org/squaremath/corpus/n-325-1024/witnesses/v1/n-0636.yaml) | [Frits Göbel, 1979](https://github.com/jlevy/squares/blob/95cef1654a567b5ace2ffef36370c3ec4dba0223/packing/cases/gobel_family/packing.py) | [Francisco Couzo](https://github.com/franciscouzo/square-packing/tree/58a7833), 2026-10-15 |

For the rational cases, the [Squares Project conversion code](https://github.com/jlevy/squares/blob/95cef1654a567b5ace2ffef36370c3ec4dba0223/packing/devtools/assemble_n1024_packings.py#L1728-L1806) used either [Sergio Fernández Rubio’s submission](https://github.com/GeiserX/squares-in-squares/blob/71e8a1c9323d369bdf30489bb4615ab087426bfc/data/submission-best.csv.gz) or the single-precision positions in [Evan Daniel’s catalogue](https://github.com/evand/square-packing/blob/06d9a4590005b3d9a75f71d902584cd2862e57b0/site/www/data/frontier.json). The catalogue also lists credits independently of the source selected for each witness. Its numerical sides may differ from the exact sides above.

## Attribution and notices

- Joshua Levy, [the squares project](https://github.com/jlevy/squares). Its [repository license](https://github.com/jlevy/squares/blob/95cef1654a567b5ace2ffef36370c3ec4dba0223/LICENSE) covers project data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and excludes third-party archives from that grant. The storage manifest gives no separate license.
- Sergio Fernández Rubio ([GeiserX](https://github.com/GeiserX/squares-in-squares), [Kaggle](https://www.kaggle.com/sergiofernndezrubio)). The [NOTICE](https://github.com/GeiserX/squares-in-squares/blob/71e8a1c9323d369bdf30489bb4615ab087426bfc/NOTICE) specifies CC BY 4.0 for his layouts, preserves third-party terms and asks that the notice accompany reuse.
- Evan Daniel, [square-packing](https://github.com/evand/square-packing/blob/06d9a4590005b3d9a75f71d902584cd2862e57b0/LICENSE), MIT. Notebook authors retain their respective credits and terms.

