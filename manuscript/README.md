# Spatial averaging changes how sequence and chromatin predict methylation differences in mouse skin

Robin Gounder and Samuel Schmidt · December 2026

This archive contains the editable XeLaTeX manuscript, bibliography, numbered reference list and 7 vector figures. The Methods section is part of the article. Study datasets and the complete numerical pipeline are separate.

## Building the paper

Install XeLaTeX with the packages listed in manuscript.tex. The original build used Times New Roman and Arial. Font substitutions can change line breaks.

From the manuscript directory, run the following command twice.

    xelatex -no-shell-escape Mouse.tex

Alternatively, edit Mouse.source and Mouse-bibliography.tsv and run the following command with Python 3.

    python build.py

The Python build regenerates Mouse.tex and Mouse-references.tsv and runs XeLaTeX twice. Back up any direct edits to the generated TeX before using it. Publication metadata is applied separately to the distributed PDF.

## Licence

The article and manuscript are available under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/). The original datasets and cited publications retain their own terms.

## AI disclosure

OpenAI Codex assisted with literature retrieval, analysis code, numerical checks, figure production and manuscript drafting.

## Supporting materials

The ZIP includes selected analysis scripts and aggregate results. The complete numerical pipeline, project dependencies and processed input matrices are outside this release.
