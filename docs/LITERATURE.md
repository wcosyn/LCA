# Literature guide

Which papers, theses and notes stand behind the LCA code, and where each
ingredient lives in the manual (`manual/lca_manual.tex`) and the code; the
references of the manual are in `manual/chapters/references.tex`.
Bibliographic data (journal, arXiv id) were checked against INSPIRE; items
marked *(unverified)* were not.

## 1. Lineage of the code

| Phase | Who | What |
|---|---|---|
| 2011 to 2014 | Maarten Vanhalst (PhD, Ghent, promotor J. Ryckebusch) | Original code: pair states in relative/c.m. HO coordinates, Moshinsky brackets, LCA norms, pair counting, one-body momentum distribution (`mainop.cpp`, pair based `density_ob3`, `norm_ob`, `rms_ob`, `kinenergy_ob`; removed in #119, last version: git tag `legacy-final`), three-body and Woods-Saxon side branches. |
| 2014-09 to 2017-09 | Camille Colle | Restructuring (CMake, class layout 2015), the manual (`manual/`, derivations in Maarten's notation, "Rewriting Maartens summations"), tensor-product and Green's-function notes, FSI work for two-nucleon knockout. Jarrick Nys (2014-15) added two-body momentum distributions and helium work. |
| 2017-11 onward | Wim Cosyn | The `_iso_` classes (all isospin channels in one pass: `IsoPaircoef`, `Isolinkstrength`, `IsoMatrixElement`), Wigner distributions (`wigner_iso_ob3`), rms and kinetic energy (`rms_iso_ob`, `kinenergy_iso_ob`), tests, performance, provenance, Python wrapper. Dylan Jeff (2021) added the `a`, `b` HO parameters and `fitcode`. |

The manual cites the papers it uses; the list below is the wider context.

## 2. Core papers (LCA and what it was applied to)

| Paper | Content | Where it shows up |
|---|---|---|
| Vanhalst, *Quantifying short-range correlations in nuclei*, PhD thesis, Ghent (2013-14) | Master reference: HO two-/three-nucleon states (ch. 2.1), the LCA and its matrix elements (2.2), appendices A (Moshinsky brackets), B (Woods-Saxon), C (correlation functions), D (matrix elements). Chapter 3 reprints the papers below (and some reaction-theory ones not listed here: factorization of two-nucleon knockout, section 3.3). | Manual sections "Definitions", "Nucleus", "Pair coupling", "Matrix elements", "One body momentum distribution". Known errors: Eq. D.37; Eq. C.6 only has an index typo (see CLAUDE.md). |
| Vanhalst, Cosyn, Ryckebusch, PRC 84, 031302(R) (2011), arXiv:1105.1038, *Counting the number of correlated pairs in a nucleus* | Pair counting in the LCA, pp/nn/np composition. | `main/pairs.cpp`, `Nucleus*`, `Pair::setfnorm` |
| Vanhalst, Ryckebusch, Cosyn, PRC 86, 044619 (2012), arXiv:1206.5151, *Quantifying short-range correlations in nuclei* | Mass dependence of correlated pairs, relation to cross-section ratios. | pair counting, `norm_iso_ob`, `results/norms*.dat` |
| Ryckebusch, Vanhalst, Cosyn, J. Phys. G 42, 055104 (2015), arXiv:1405.3814, *Stylized features of single-nucleon momentum distributions* | **The LCA definition for momentum distributions.** G = S prod(1 + l(i,j)), l = -g_c + f_{sigma tau} sigma.sigma tau.tau + f_{t tau} S_ij tau.tau (Eq. 2, 3); effective operator Omega_eff = G^dagger Omega G expanded to terms linear and quadratic in l (Eqs. 6-12, one-body operator becomes one- plus two-body); normalisation N expanded to the same order (Eq. 15, Table 1 gives N); HO frequency hbar omega = 45 A^{-1/3} - 25 A^{-2/3} MeV (Eq. 16), i.e. the defaults `a=45`, `b=25`; pair states in (r12, R12) coordinates |n l S j m_j, N L M_L, T M_T> (Eqs. 17, 18); hard (Gearhart) central function and VMC spin-isospin/tensor functions (Pieper), the `hardcore|vmc` switch. | `density_iso_ob3` (`get_me`, `get_me_corr_left/right/both` = the terms Omega^{[1]}, Omega^{[1],l}, Omega^{[1],q}), `norm_iso_ob`, `correlation_functions.h`, manual "One body momentum distribution" |
| Ryckebusch, Cosyn, Stevens, Casert, Nys, PLB 792, 21 (2019), arXiv:1808.09859, *The isospin and neutron-to-proton excess dependence of short-range correlations* | LCA for 14 nuclei A = 4 to 208 including N != Z; pair composition. | `NucleusIso`, `normob_iso`, `results/norms*.dat` |
| Ryckebusch, Cosyn, Vieijra, Casert, PRC 100, 054620 (2019), arXiv:1907.07259, *Isospin composition of the high-momentum fluctuations in nuclei from asymptotic momentum distributions* | np/pp/nn split of the high-momentum tail; the iso output channels. | `obmd ... iso`, reference `dens_iso_ob5*` |
| Cosyn, Ryckebusch, PLB 820, 136526 (2021), arXiv:2106.01249, *Phase-space distributions of nuclear short-range correlations* | Wigner distributions w(r,k) in the LCA; kinetic energy and rms radius from w(r,k) (12C, 40Ca, 48Ca; SRC reduce the 48Ca neutron skin by up to 10%). Derivations: `~/writings/Notes/wigner/Wigner_LCA_derivation.pdf`, `LCA_rms_derivation.pdf`. | `wigner_iso_ob3`, `rms_iso_ob`, `kinenergy_iso_ob`, `obwd`, `rms_calc` |

Reaction-theory papers of the Ghent group (knockout factorization, FSI, transparencies, density-dependence of knockout) are left out on purpose: they do not use this code. Colle's PhD thesis (C. Colle, *Hunting for nuclear short-range correlations: the connection to electroinduced two-nucleon knockout reactions*, Ghent 2016-2017, supervisor J. Ryckebusch, 123 pp.) is at `~/writings/Referee/Old_students/phd_colle/phd_Colle.pdf` (owner's referee notes next to it: `colle_notes.txt`). It is mostly reaction theory (factorization of exclusive 2N knockout, FSI, mass/isospin dependence of SRC; Ch. 3, App. A, B), which does not use this code. The part relevant here is Ch. 2: momentum distributions, SRC, and the "LCA recipe" (Sec. 2.5: parameterization of the correlation operators, single-particle HO basis). It is a short summary, not a derivation: the derivations stay in Maarten's thesis and the manual.

Other calculations to compare with (not LCA; tables on the website of the Argonne theory group; those that the notebooks use are in `notebooks/vmc_tables/`):

| Paper | Content |
|---|---|
| Wiringa, Schiavilla, Pieper, Carlson, PRC 89, 024305 (2014), arXiv:1309.3794, *Nucleon and nucleon-pair momentum distributions in A <= 12 nuclei* | variational Monte Carlo with AV18 + Urbana X: single nucleons for A <= 12, pp and pn pairs for A <= 8 |
| Forest, Pandharipande, Pieper, Wiringa, Schiavilla, Arriaga, PRC 54, 646 (1996), arXiv:nucl-th/9603035, *Femtometer toroidal structures in nuclei* | overlap of 6Li with alpha + deuteron (`notebooks/vmc_tables/li6.ad`), used in `two_body.ipynb` section 8 |
| Piarulli, Pastore, Wiringa, Brusilow, Lim, PRC 107, 014314 (2023), arXiv:2210.02421, *Densities and momentum distributions in A <= 12 nuclei from chiral effective field theory interactions* | the same method with the Norfolk interactions, one- and two-body |
| Lonardoni, Lovato, Pieper, Wiringa, PRC 96, 024326 (2017), arXiv:1705.04337, *Variational calculation of the ground state of closed-shell nuclei up to A = 40* | cluster variational Monte Carlo with AV18 + Urbana IX: 16O, 40Ca |

## 3. Method references (mathematical machinery)

| Topic | References | Code |
|---|---|---|
| Moshinsky / Talmi-Brody transformation brackets | Moshinsky, Nucl. Phys. 13, 104 (1959); Moshinsky and Brody, Nucl. Phys. 17, 16 (1960); Lejeune, CPC 2, 231 (1971); Feng and Tamura, CPC 10, 87 (1975); Buck and Merchant, NPA 600, 387 (1996); Ursescu et al, CPC 173, 140 (2005) (symbolic brackets) | `recmosh.h`, cache `data/mosh/` |
| Group theory of the HO | Moshinsky, Nucl. Phys. 82, 241 (1966) | `shell.h`, `wavefunctionp.h` |
| Angular momentum recoupling | Racah, Phys. Rev. 62, 438 (1942); Rasch and Yu (3j storage scheme) | `threej.h` |
| HO overview, UCOM comparison | `~/writings/Articles/2012 - Pairspaper/Overview.pdf` (Maarten's HO/Moshinsky notes), `UCOMnotes`; Roth, Neff, Feldmeier, Prog. Part. Nucl. Phys. 65, 50 (2010) | manual, App. Conventions |
| Wigner function with SRC (comparison) | Neff, Feldmeier, arXiv:1610.04066 (deuteron) | `wigner_iso_ob3` |
| Hankel transforms of correlation functions | thesis App. C, manual, App. One-body distributions ("Previous expressions") | `density_ob_integrand_cf` |

## 4. Mapping thesis, manual and code

| Topic | Thesis | Manual (`lca_manual.tex`) | Code |
|---|---|---|---|
| HO single-particle states, shells | 2.1.1 | App. Conventions | `shell.h`, `nucleus*.h` |
| Two-nucleon states, Moshinsky | 2.1.2, App. A | Sec. on pairs, App. Pair matrix elements and strengths | `projected_links.h`, `pair.h`, `newcoef.h`, `paircoef.h`, `isopaircoef.h`, `recmosh.h` |
| Three-nucleon states | 2.1.3 | replaced by pair + spectator (Sec. Two-body momentum distributions) | `spectator_density.h`; reference: `triplet*.h`, `threebodycoef` |
| Woods-Saxon | 2.1.4, App. B | Sec. Woods-Saxon mean field, App. Mean field and estimates of the tail | `mean_field.h`; old side branch: `wswf.h`, `wsnucleus*.h`, `wspair.h` |
| LCA operator, norms, isospin channels | 2.2.1 | Sec. The low-order correlation operator approximation | `operator_virtual*.h` |
| LCA matrix elements | 2.2.2, App. D | App. Pair matrix elements and strengths | `norm_iso_ob`, `isolinkstrength.h`, `projected_links.h` |
| Correlation functions | App. C | Sec. The low-order correlation operator approximation, App. Conventions | `correlation_functions.h`, `fitcode` |
| Momentum distribution, density | 3.4 | Sec. One-body observables, App. One-body distributions | `one_body_density.h`, `density_iso_ob3` |
| Two-body distributions | 3.6 (and 3.3 for the reaction context) | Sec. Two-body momentum distributions, App. Two-body distributions | `pair_density.h`, `spectator_density.h`, `lca::TwoBodyNorm`; reference: `lca::TripletRelativeDensity`, `lca::PairSumDensity` |
| Wigner distribution, radii, kinetic energy | not in the thesis | Sec. One-body observables, App. One-body distributions | `wigner_density.h`, `wigner_iso_ob3`, `rms_iso_ob`, `kinenergy_iso_ob` |
| Spectral function | not in the thesis | Sec. and App. Spectral function | `spectral_function.h`, `two_hole_density.h`, `hole_energies.h` |

## 5. Spectral function

Used for `lca::HoleStrength`, `lca::TwoHoleDensity` and `lca::SpectralFunction`:

- Ryckebusch et al., PRC 49, 2704 (1994), nucl-th/9310027: energy distribution
  of a hole state (Breit-Wigner, width growing with the distance to the Fermi
  energy) and of two holes as the folding of two single ones.
- Banerjee, McKean (2026), arXiv:2612.14266: mean-field part per shell with
  Gaussian widths plus a correlated part (convolution of Ciofi degli Atti and
  Simula, pn pairs only); thresholds and tables for 12C, 16O, 40Ar. Compared
  with our two-hole part in the manual (section "Comparison with a
  convolution model").
- Energies and widths of the shells in `data/energies`: Jiang et al., PRD 105,
  112002 (2022), arXiv:2203.01748 (40Ar(e,e'p)); Ankowski, Sobczyk, PRC 77,
  044311 (2008), arXiv:0711.2031 (40Ca, 16O); McKean et al., PRD 112, 032009
  (2025), arXiv:2502.10629 (12C, 16O, 40Ar); Fissum et al., PRC 70, 034606
  (2004), nucl-ex/0401021 (16O(e,e'p)).
- Benhar, Fabrocini, Fantoni, Sick, Nucl. Phys. A 579, 493 (1994): spectral
  functions of the `pke*` tables of GENIE and NuWro, compared in the manual.
- Wang et al., Chinese Physics C 45, 030003 (2021), AME2020: measured masses,
  separation energies of one and two nucleons (table in `src/hole_energies.cpp`).

Background, in the order I would read them for this code base:

1. Ciofi degli Atti, Simula, PRC 53 (1996), nucl-th/9507024: realistic
   spectral function model (mean field plus correlated part from the n(k)).
2. Artiles, Sargsian, PRC 94 (2016), arXiv:1606.00468: multinucleon SRC
   model of spectral functions, the closest to a pair-based picture.
3. Dickhoff, Barbieri, Prog. Part. Nucl. Phys. 52 (2004), nucl-th/0402034:
   self-consistent Green's function review; the Dickhoff slides
   `WimDickhofPreparatory.pdf` (in the OneDrive project folder) and Barbieri's
   notes in the repo history are the same material.
4. Rios, Polls, Dickhoff, PRC 89 (2014), arXiv:1312.7307: density and
   isospin dependence of high-momentum components (SCGF comparison for
   n(k)).
5. Benhar, Fabrocini, Fantoni, Nucl. Phys. A 497 (1989): nuclear matter
   spectral function (correlated basis).
6. Ryckebusch, Vanhalst, Cosyn (arXiv:1405.3814, section 2) quote spectral-function studies in
   nuclear matter: the correlated strength is dominated by the 2p1h
   (A-2 core plus two correlated nucleons) pieces, which is the picture the
   shell-pair classes of ROADMAP section 4 rely on.
7. Dieperink, de Forest, Phys. Rev. C 10, 543 (1974) (read; not on arXiv):
   removal of the c.m. motion for the oscillator shell model. A hole state of
   the shell model has spurious components that are holes in higher shells.
   Occupations per state: (A/(A-1))^N for the last shell with N quanta, 16O
   0s 4/5 and 0p 16/15, 40Ca 0s 1410/1521, 0p 1400/1521, sd 1600/1521
   (`test_two_hole_density`). Also a correction of single-particle energies,
   4-5 MeV more binding for 0s in 16O, which the code does not have.
8. Van Neck, Waroquier, Dieperink, Pieper, Pandharipande (1998),
   nucl-th/9804067 (read): the same in the VMC calculation of 16O(e,e'p). The
   0p spectroscopic factor increases by 7%; Woods-Saxon functions give
   practically the oscillator values, which supports an oscillator-based c.m.
   correction for `meanfield=ws`.
