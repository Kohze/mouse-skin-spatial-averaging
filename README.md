# Spatial averaging changes how sequence and chromatin predict methylation differences in mouse skin



Robin Gounder (Vaionex Corporation) and Samuel Schmidt (Vaionex Corporation and Cornell University)



**[Read the paper (PDF)](Spatial%20averaging%20changes%20how%20sequence%20and%20chromatin%20predict%20methylation%20differences%20in%20mouse%20skin.pdf)** · [Zenodo DOI](https://doi.org/10.5281/zenodo.25697274) · [Editable manuscript](manuscript/Mouse.tex) · [Build instructions](manuscript/README.md) · [Immutable release](https://github.com/Kohze/mouse-skin-spatial-averaging/releases/tag/preprint-2026-12-29-disclosure)



## Abstract



Do chromatin profiles become more informative at larger genomic distances, or does averaging change what we predict? We compared age-associated methylation differences in mouse tail skin with differences following inflammation at month 24 across 11,640 intergenic windows. We measured how much covariance between contrasts each predictor family removed on held-out chromosomes when added last. At 100–200 kb, sequence removed 21.2 percentage points more than histone profiles. At 3.2–6.4 Mb the contributions were nearly equal. Averaging in 2 Mb blocks on the same 188,010 pairs gave histone profiles a 23.8-point advantage, although both contributions fell in absolute units. Rescoring fixed predictions explained most of the shift. Of the mean squared error advantage at month 24 after averaging, 96% came from predicting the average of the two contrasts. The gain for their difference was uncertain. The shift was uncertain in the most stringently filtered regions. On CpGs shared across six collections, averaging shifted the covariance comparison towards histone profiles every time. After averaging on this shared grid, histone profiles gave lower squared error for the single ageing contrast. Sequence gave lower exposure error than histone profiles in all six point estimates. At months 12, 18 and 24, however, the control covariates alone predicted exposure better than either expanded model.



## Files



The 20-page paper includes Methods and 35 references. The manuscript directory contains all typesetting inputs. The release includes the PDF, a standalone manuscript ZIP and SHA-256 checksums. The manuscript archive is for rebuilding the article. It excludes participant-level measurements.



## Licence



[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)

## AI disclosure

OpenAI Codex assisted with literature retrieval, analysis code, numerical checks, figure production and manuscript drafting.

## Supporting materials

The ZIP includes selected analysis scripts and aggregate results. The complete numerical pipeline, project dependencies and processed input matrices are outside this release.
