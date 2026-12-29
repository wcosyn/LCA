# LCA v2.0

*Draft; the text of the GitHub release. The date and the DOI are filled in at the release. Written by Claude (Anthropic) at the request of Wim Cosyn.*

The LCA code calculates properties of nuclei with short-range correlations (SRCs) in the low-order correlation operator approximation: central, tensor and spin-isospin correlation operators act on the pairs of an independent-particle model. Version 2.0 is a complete revision of version 1.0 (October 2025). It corrects several errors, calculates most distributions in seconds, also for 208Pb, and adds two-body distributions, spectral functions, densities, Woods-Saxon mean fields and a Python module. It is the first version with a license: the GNU General Public License, version 3 or later.

## Are my older results affected?

The norms of v1.0 are correct: the present code gives the same ones in six digits for light nuclei and within 0.05% for 208Pb. The momentum distributions of the pp, nn and np pairs and of the whole nucleus, and everything for nuclei with N = Z, agree with v1.0 within its numerical accuracy, which is better than 0.5% of the maximum for light nuclei. Repeat your calculation in these cases:

| results from v1.0 or older code | size of the change |
|---|---|
| `obmd`, protons and neutrons separately, N ≠ Z | 1 to 6% of the maximum of n(p); 3 to 20% of the correlated part |
| `obwd`, protons and neutrons separately, N ≠ Z | up to 1% |
| proton and neutron radii, N ≠ Z | up to 0.005 fm for 48Ca, 0.011 fm for 124Xe; the radius of the whole nucleus changes by less than 0.001 fm |
| `obmd` and `obwd` of heavy nuclei | numerical accuracy: about 1% of the maximum for 48Ca; for 208Pb two approximations with errors of up to 3% each in `obmd` |
| two-body momentum distributions | **do not use the older results**: wrong normalization of the mean-field and two-body parts, wrong shape of the three-body part beyond 4He. In v1.0 itself `tbmd_rel` stops with an error |
| fitted oscillator parameters (`fitcode`) | ħω 0.1 to 0.5% larger, because the charge radius of 108Ag had been entered incorrectly. The default a = 45, b = 25 is not affected |

The kinetic energies and radii published in Phys. Lett. B 820, 136526 (2021) are reproduced, the kinetic energies within 0.1 MeV per nucleon. They were integrated up to 4.9 fm⁻¹; the complete values are 0.4 to 2 MeV higher.

Section 8 of the README lists every correction with its commit, and the manual summarizes them (section "Comparison with the previous code").

## New

**Quantities**
- Two-body momentum distributions n₂(k) and n₂(k, P), also with the angle between k and P, for measured pp, nn and np pairs. The three-body part, in which the measured pair contains only one correlated nucleon, is included for all nuclei and can be divided by the type of the correlated pair and the third nucleon.
- Spectral functions P(p, E) of protons and neutrons, with tables in the formats of the event generators GENIE and NuWro. These tables have not been tested in the generators yet.
- Densities ρ(r) and charge densities, and the kinetic energy per isospin channel.
- Division of the results: by correlation operator, by the quantum numbers of the correlated pair, by the spin and isospin of the measured pair, and of n(p) by pairs of shells.

**Physics input**
- Woods-Saxon mean fields: a standard potential (`meanfield=ws`), and one that was fitted with the correlations included to charge radii, charge densities and separation energies of eight nuclei from 12C to 208Pb (`meanfield=wsfit`).
- Removal of the motion of the center of mass (`cm=yes`): exact for oscillator functions, and for Woods-Saxon functions partly exact and partly approximate (table in the manual).
- Fits of the oscillator parameters to the charge radii of up to 846 nuclei.

**Use**
- Python module: `lca.Nucleus(12, 6, "C12").obmd()` calculates in memory; it also reads the output files.
- Installation with `pip install git+https://github.com/wcosyn/LCA`, or with Docker or Apptainer.
- Four notebooks with results and comparisons: <https://wcosyn.github.io/LCA/>.
- A new manual (`manual/lca_manual.pdf`) with all derivations, the checks and a guide to the code.
- Every output file contains the version of the code, the command and all parameters.

**Speed.** With 4 threads and oscillator functions, 208Pb takes 2 to 3 s for the momentum distribution, 5 s for the Wigner distribution and 12 s for the two-body distributions. Woods-Saxon functions take longer: 27 s, 2.7 minutes and about 5 minutes.

**Checks.** 254 automatic tests compare with closed forms, with independent calculations and with the previous methods. They run for every change, also with tools that detect memory errors.

## What to change in your scripts

| v1.0 | v2.0 |
|---|---|
| output files `dens_iso_ob5.*`, `wigner_iso_ob2.*` | `<outdir>/<nucleus>/<settings>/obmd.<channel>.dat`, `obwd.<channel>.dat`. `layout=legacy` gives the old names |
| `obmd ... pp`, `nn`, `np`, `all` as isospin argument | only `iso`: all channels in one calculation |
| drivers `normob`, `rms` | `normob_iso`, `radius` |
| `rms_calc`: table with 16 columns | 8 columns; `variants=all` for the old table |
| wrong arguments partly ignored | an error message and exit status 2 |
| classes `density_ob3`, `norm_ob`, `rms_ob`, ... | removed; the last version that has them is the tag `legacy-final` |
| any recent C++ compiler | GCC 9 or later (C++17); Python 3.8 or later for the module |

`hard=1` and `soft=0`, now also written `hardcore` and `vmc`, and a, b as the last arguments of `obmd` still work.

## Known limitations

- The LCA contains correlations of two nucleons to low order. Three-body correlations and long-range correlations are not included.
- Compared with variational Monte Carlo calculations (AV18), the relative momentum distributions n₂(k) of 4He and 12C agree within 12% between 0.5 and 1 fm⁻¹. At higher momenta the LCA gives 0.6 to 1.0 times the number of pairs.
- The largest difference is found for np pairs at rest (P = 0): in 12C the LCA gives one quarter to one half of the Monte Carlo result above 1.5 fm⁻¹, in 6Li 7 to 20%. The tensor correlation function has too short a range, and the 0p shell is filled with occupation numbers, without clusters or LS coupling.
- With `wsfit` the charge density in the center is 13 to 20% too high for 40Ca, 48Ca and 208Pb. `wsfit` is not meant for 4He; use the default oscillator parameters with `cm=yes` there.

## Citation and thanks

Please cite the articles in `CITATION.cff` together with this version (DOI: *to be added*). Authors: Camille Colle, Wim Cosyn, Jan Ryckebusch and Maarten Vanhalst; `AUTHORS.md` describes who did what, and which data of others are included. The revision was written to a large extent with Claude (Anthropic), under the direction of Wim Cosyn.
