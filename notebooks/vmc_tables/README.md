# Single-nucleon momentum distributions from variational Monte Carlo

Tables of the theory group of Argonne National Laboratory (R. B. Wiringa and collaborators). They are not results of this code; the notebook `one_body.ipynb` compares with them.
The files are unmodified copies, saved in December 2026 from the page "Single-Nucleon Momentum Distributions", https://www.phy.anl.gov/theory/research/momenta/norfolk.html. Look there for newer versions and for other nuclei.

**When you use these numbers, cite the papers below, not this repository.** The page asks for the first two.

| File | Nucleus | Interaction | Date in the file | Paper |
|---|---|---|---|---|
| `he4.momentum` | 4He | AV18 + Urbana X | 18-Dec-12 | [1] |
| `be9.momentum` | 9Be | AV18 + Urbana X | 05-Sep-13 | [1] |
| `c12.momentum` | 12C | AV18 + Urbana X | 12-Jun-18 | [1] |
| `o16.momentum` | 16O | AV18 + Urbana IX, cluster VMC | 09-Dec-16 | [3] |
| `ca40.momentum` | 40Ca | AV18 + Urbana IX, cluster VMC | 16-Mar-17 | [3] |
| `he4_ias.momenta` | 4He | Norfolk NV2+3-Ia* | 25-Jun-19 | [2] |
| `c12_ias.momenta` | 12C | Norfolk NV2+3-Ia* | 29-May-19 | [2] |

1. R. B. Wiringa, R. Schiavilla, S. C. Pieper, J. Carlson, *Nucleon and nucleon-pair momentum distributions in A <= 12 nuclei*, Phys. Rev. C 89, 024305 (2014), [arXiv:1309.3794](https://arxiv.org/abs/1309.3794)
2. M. Piarulli, S. Pastore, R. B. Wiringa, S. Brusilow, R. Lim, *Densities and momentum distributions in A <= 12 nuclei from chiral effective field theory interactions*, Phys. Rev. C 107, 014314 (2023), [arXiv:2210.02421](https://arxiv.org/abs/2210.02421)
3. D. Lonardoni, A. Lovato, S. C. Pieper, R. B. Wiringa, *Variational calculation of the ground state of closed-shell nuclei up to A = 40*, Phys. Rev. C 96, 024326 (2017), [arXiv:1705.04337](https://arxiv.org/abs/1705.04337)

Normalisation: (2 pi)^-3 int d^3k rho(k) = number of nucleons, k in fm^-1, rho in fm^3. The distributions of this code are n(k) = rho(k) / (2 pi^2).
For T = 0 nuclei there is one set (protons = neutrons); `be9.momentum` has the neutrons first, then the protons.
