# Momentum distributions from variational Monte Carlo

Tables of the theory group of Argonne National Laboratory (R. B. Wiringa and collaborators). They are not results of this code; the notebooks `one_body.ipynb` and `two_body.ipynb` compare with them.
The files are unmodified copies, saved in December 2026 from the pages "Single-Nucleon Momentum Distributions", https://www.phy.anl.gov/theory/research/momenta/norfolk.html, and "Two-Nucleon Momentum Distributions",
https://www.phy.anl.gov/theory/research/momenta2/norfolk.html. Look there for newer versions and for other nuclei.

**When you use these numbers, cite the papers below, not this repository.** The pages ask for the first two.

Single nucleons:

| File | Nucleus | Interaction | Date in the file | Paper |
|---|---|---|---|---|
| `he4.momentum` | 4He | AV18 + Urbana X | 18-Dec-12 | [1] |
| `be9.momentum` | 9Be | AV18 + Urbana X | 05-Sep-13 | [1] |
| `c12.momentum` | 12C | AV18 + Urbana X | 12-Jun-18 | [1] |
| `o16.momentum` | 16O | AV18 + Urbana IX, cluster VMC | 09-Dec-16 | [3] |
| `ca40.momentum` | 40Ca | AV18 + Urbana IX, cluster VMC | 16-Mar-17 | [3] |
| `he4_ias.momenta` | 4He | Norfolk NV2+3-Ia* | 25-Jun-19 | [2] |
| `c12_ias.momenta` | 12C | Norfolk NV2+3-Ia* | 29-May-19 | [2] |

Pairs of nucleons with AV18 + Urbana X, papers [1] and [2] (q = relative momentum (k1 - k2)/2, Q = total momentum k1 + k2):

| File | Nucleus | Content | Date in the file |
|---|---|---|---|
| `he4_qNN.table` | 4He | np, pp pairs, function of q | 11-Sep-13 |
| `be9_qNN.table` | 9Be | nn, np, pp pairs, function of q | 04-Apr-15 |
| `c12_qNN.table` | 12C | np, pp pairs, function of q | 28-Apr-19 |
| `he4_QNN.table` | 4He | np, pp pairs, function of Q | 11-Sep-13 |
| `c12_QNN.table` | 12C | np, pp pairs, function of Q | 04-May-19 |
| `he4_qST.table` | 4He | pairs with spin S and isospin T, function of q | 30-Oct-13 |
| `c12_qST.table` | 12C | the same | 28-Apr-19 |
| `he4.tabtot.table` | 4He | np, pp pairs, function of q for every Q, averaged over the angle | 28 May 2022 |
| `c12.tabtot.table` | 12C | the same | 18 May 2021 |
| `li6.tabtot.table` | 6Li | the same | 31 May 2022 |
| `he4.tabin.table` | 4He | the part of `he4.tabtot.table` from pairs with a separation below 2.5 fm (can be negative) | 28 May 2022 |
| `c12.tabin.table` | 12C | the same | 18 May 2021 |
| `li6.tabin.table` | 6Li | the same | 31 May 2022 |

Pairs of nucleons with the Norfolk interactions, paper [2]:

| File | Nucleus | Interaction | Content | Date in the file |
|---|---|---|---|---|
| `he4_ias.momenta2` | 4He | NV2+3-Ia* | np, pp pairs, function of q | 25-Jun-19 |
| `he4_iibs.momenta2` | 4He | NV2+3-IIb* | the same | 25-Jun-19 |
| `c12_ias.momenta2` | 12C | NV2+3-Ia* | the same, integrated over Q < 4 fm^-1 only | 11-May-19 |
| `he4_ias.tabtot.table` | 4He | NV2+3-Ia* | np, pp pairs, function of q for every Q, averaged over the angle | 28 May 2022 |
| `li6_ias.tabtot.table` | 6Li | NV2+3-Ia* | np, pp pairs, function of q for every Q, averaged over the angle | 01 Jun 2022 |
| `c12_ias.tabtot.table` | 12C | NV2+3-Ia* | the same, Q up to 4 fm^-1 | 07-Nov-19 |
| `he4_ias.qST` | 4He | NV2+3-Ia* | pairs with spin S and isospin T, function of q | 25-Jun-19 |
| `he4_iibs.qST` | 4He | NV2+3-IIb* | the same | 25-Jun-19 |

These interactions have a short-range cutoff 2/R_S of about 2.5 fm^-1 (Ia*) and 2.9 fm^-1 (IIb*), arXiv:1606.06335: do not use them as a reference for the tail above it.

The header of `c12_ias.momenta2` says AV18+UX. The page lists it as NV2+3-Ia*, and it is: it equals the table `c12_ias.tabtot.table` (header NV2+3-Ia*) of the same page, integrated over Q, to four digits, and differs from
the AV18+UX table `c12_qNN.table` by a factor of 2 to 3 at 2 to 3 fm^-1.

1. R. B. Wiringa, R. Schiavilla, S. C. Pieper, J. Carlson, *Nucleon and nucleon-pair momentum distributions in A <= 12 nuclei*, Phys. Rev. C 89, 024305 (2014), [arXiv:1309.3794](https://arxiv.org/abs/1309.3794)
2. M. Piarulli, S. Pastore, R. B. Wiringa, S. Brusilow, R. Lim, *Densities and momentum distributions in A <= 12 nuclei from chiral effective field theory interactions*, Phys. Rev. C 107, 014314 (2023), [arXiv:2210.02421](https://arxiv.org/abs/2210.02421)
3. D. Lonardoni, A. Lovato, S. C. Pieper, R. B. Wiringa, *Variational calculation of the ground state of closed-shell nuclei up to A = 40*, Phys. Rev. C 96, 024326 (2017), [arXiv:1705.04337](https://arxiv.org/abs/1705.04337)

Normalisation: (2 pi)^-3 int d^3k rho(k) = number of nucleons, k in fm^-1, rho in fm^3. The distributions of this code are n(k) = rho(k) / (2 pi^2).
Pairs: (2 pi)^-3 int d^3q rho(q) = number of pairs, n2(k) = rho(q) / (2 pi^2), the same for Q, and n2(k, P) = rho(q, Q) / (4 pi^4).
For T = 0 nuclei there is one set (protons = neutrons); `be9.momentum` has the neutrons first, then the protons.

Overlap of wave functions:

| File | Content | Interaction | Date in the file |
|---|---|---|---|
| `li6.ad` | overlap of 6Li with an alpha particle and a deuteron, S and D wave, as a function of the relative momentum and of the distance (output of the VMC program) | AV18 + Urbana IX | 22-Apr-04 |

From the page "Older VMC Spectroscopic Overlaps", https://www.phy.anl.gov/theory/research/overlap_old. Paper: J. L. Forest et al., Phys. Rev. C 54, 646 (1996), arXiv:nucl-th/9603035. The values in momentum space, squared and divided by (2 pi)^3, integrate with k^2 dk to the spectroscopic factor 0.855 that the file gives.
