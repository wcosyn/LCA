# Authors

This code calculates nuclear short-range correlations in the low-order correlation operator approximation (LCA). It started in the group of Jan Ryckebusch at Ghent University.

| Author | Period | Contribution |
|---|---|---|
| Camille Colle | 2014-2017 | Restructuring of the code, build system, documentation of the code, first manual |
| Wim Cosyn (maintainer) | since 2017 | All isospin channels in one calculation, Wigner distributions, radii and kinetic energy; revision of 2026: new calculation of the one- and two-body distributions, spectral functions, Woods-Saxon mean field, center-of-mass corrections, tests, Python module, manual and notebooks |
| Maarten Vanhalst | 2011-2014 | Original code (PhD thesis, Ghent University): pairs of nucleons in relative and center-of-mass coordinates, Moshinsky brackets, correlation operators, norms, pair counting, momentum distributions, Woods-Saxon functions |

Maarten Vanhalst's code was imported into this repository by others, so the git history does not show Vanhalst as an author.

The form in which the code should be cited, with affiliations and ORCID iDs, is in `CITATION.cff`.

## Other contributions

- Jan Ryckebusch: supervision of the original project, development of the LCA.
- Dylan Jeff (2021): first version of the program that fits the oscillator parameters (`fitcode`), since rewritten.
- Jarrick Nys (2014-2015): two-body momentum distributions and work on helium, based on this code. These files are in the git history and no longer in the present version.

## Use of AI tools

The revision that started in December 2026 was written to a large extent with Claude (Anthropic), at the request and under the direction of Wim Cosyn. The commits concerned have a `Co-Authored-By: Claude` line.

## License

The code is free software under the GNU General Public License, version 3 or (at your option) any later version, see `LICENSE`. Jan Ryckebusch agreed on behalf of the authors who worked at Ghent University (December 2026).

## Data from other sources

These files contain published results of others and are not covered by the license of the code. Cite their sources when you use them:

- `notebooks/vmc_tables/`: variational Monte Carlo momentum distributions of the Argonne theory group; references in `docs/LITERATURE.md`.
- `notebooks/deuteron.table`: deuteron wave functions, calculated from published parametrizations, sources at the top of the file.
- `data/radii/`, `data/densities/`: measured charge radii and charge densities, sources at the top of the files.
- `data/energies/`: energies and widths of the shells from the literature, sources in the files.

## Libraries

The library uses the GNU Scientific Library (GSL, GNU General Public License, version 3 or later), which is not part of this repository.
