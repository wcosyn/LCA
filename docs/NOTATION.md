# Notation: manual and code

Working list for the ROADMAP item "same variable names in the manual and the code". It lists the quantities whose name differs between
manual, code and papers, or whose name means more than one thing. Column "proposal": the name to use in both (agreed). Column "code": the name before the
renaming; section 7 says which steps are done. Names that already agree (`n l S j N L T`, `nu`, `Lambda`, ...) are left out.

A and B are the bra and ket pair states. "Manual" is `manual_reorg.tex` with `parts/` (the earlier manual). `lca_manual.tex` uses the names in the column "proposal", like the code; `a`, `b` there are the pair states `A`, `B` without the magnetic quantum numbers (`ProjectedLinks::Link::a`, `b`; table in its appendix A). The master formula is the last equation of the comparison with
thesis Eq. D.37 in `parts/onebody_momdistr.tex`: number 49 in `manual_reorg.tex`, 56 in the old `manual.tex`.

## 1. Angular momenta of the momentum and Wigner distributions

| # | quantity | master formula | derivation before it | `new_msum.tex` | `new_wigner.tex` | code | proposal |
|---|---|---|---|---|---|---|---|
| 1 | multipole of the c.m. momentum in chi of B; couples with L_A to q | k' | K' | l | B | `l` (`k2` in `doi3_struct`) | **l_b**, `lb` |
| 2 | multipole of the c.m. momentum in chi of A; couples with L_B to q | k | K | l_a | A | `la` (`k1` in `doi3_struct`) | **l_a**, `la` |
| 3 | multipole of the one-body momentum | l_1 | k | k | k | `k` | **k** |
| 4 | coupling of (L_A, l_b) and (L_B, l_a); in the Wigner distribution also the order of the Bessel functions of r | q | J | q | C | `q` | **q** |
| 5 | relative orbital momentum after the correlation operator | l_p, l_q' | l_p, l_q' | k_A, k_B | l_p, l_q' | `kA`, `kB`; `k` in the terms of norm, rms, kinetic energy that are diagonal in T | **l'_A, l'_B**, `lpA`, `lpB`; l', `lp` where bra and ket have the same one |
| 6 | total angular momentum j + L | - | - | calligraphic J; J in the shell-pair part | - | `J` | **J** (after 4 is q everywhere) |
| 7 | projection of S | m_S | m_S | M_S | m_S, M_S | `MS` | **M_S** |

Remarks:
- The old code name `l` (1) is also the relative orbital momentum (`State::l`, `getl()`), and it belongs to B while its name does not say so.
- `kA` (5) and `k` (3) are different kinds of quantities with the same letter, and occur in the same 3j symbols, (k_B l_b k) and (k_A l_a k). With the proposal these are
  (l'_B l_b k) and (l'_A l_a k): the prime means "after the correlation operator" (the tensor operator takes l_A to l'_A), and k is only the multipole (3). The prime is
  free for this because bra and ket get the subscripts A, B (8).
- `la` (2) and `lA` (relative orbital momentum of A) differ only in the case of the subscript: capital A, B = pair state, small a, b = multipole.
- In `rms_iso_ob` and `kinenergy_iso_ob` the sum over the intermediate state is called `k`; it is l'_A = l'_B there, not (3).
- `get_central_me`, `get_tensor_me`, `get_spinisospin_me( la, l, ... )` used `la` for (5), now `lp` in the iso classes and `tensor_me.h`. `RecMosh` uses `la` for an orbital
  momentum that is not (2), and `get_tensor_me` uses `J` for j.

## 2. Pair states

| # | quantity | manual | code | proposal |
|---|---|---|---|---|
| 8 | bra and ket | A, A' with unprimed and primed numbers (n, n'); A, B with subscripts (`new_msum.tex`, `new_rms.tex` partly); ab (`new_kinetic.tex`) | `nA`, `nB` (distributions, cross terms); `n1`, `n2` (norm, rms, kinetic energy); `pc1`, `pc2` | **A, B with subscripts**: n_A, n_B |
| 9 | the two nucleons | alpha_1, alpha_2 (n_1 l_1 j_1); alpha, beta | `n1 l1 two_j1` (`Newcoef`), also (8) in other files | **subscripts 1, 2 only for nucleons** |
| 10 | link strength | V_AB; C_A C_B | `links`, `pplink`; `val` | **V_AB** in the manual, code unchanged |
| 11 | np channels | p(n), n(p); np_p, np_n; "np and pn" (`new_classes.tex`) | `np_p`, `np_n` | **np_p, np_n** |
| 12 | nucleon isospin projection | t_1; m_t; m_{t_1} | `two_t1` (twice the value, 1 = proton), `t` (also twice the value) | **t_1** in the manual, code unchanged |

## 3. Momenta, coordinates, radial integrals

| # | quantity | manual | papers | code | proposal |
|---|---|---|---|---|---|
| 13 | one-body momentum | p_1, p; q (`new_radial.tex`) | k (2021) | `k` (writers, output column), `q` (`density_ob_integrand_cf`), `p` (`dens_ob_params`, not used) | **p**, `p`; the column in the output files stays `k` |
| 14 | c.m. momentum | P_12, P | P_12 | `P` | **P** |
| 15 | dimensionless c.m. momentum P/sqrt(nu) | X | - | `X` | **X**, nothing else called X (17, 24) |
| 16 | relative and c.m. coordinate | r_12, R_12; r, R | r_12, R_12 | `r` | **r_12, R_12** where the position r of the Wigner distribution occurs, else r, R |
| 17 | Hankel integral of R_nl times correlation function | chi; X^{kA} (`new_wigner.tex`); F_{p_1} (`matrixelements_bis_code.tex`) | - | `get_com_values`, `get_value`, "chi" in the comments | **chi**, orders (k, l_a) and (k, l_b) |
| 18 | its order in P | K; k, k' | - | `l` in `density_ob_integrand_cf`, called with `la` or `l` | **l_a / l_b** |
| 19 | total power of P | idx, "index", 2+L+L'+2i+2j without the Jacobian | - | `index`, loop variable `i` in `get()` | **idx** in the manual, `index` in the code |

## 4. HO functions and correlation functions

| # | quantity | manual | papers | code | proposal |
|---|---|---|---|---|---|
| 20 | normalisation of R_nl without nu | N_{nl}; calligraphic N_{nl} (`new_radial.tex`) | - | `ho_norm( n, l )` | **N_{nl}**; calligraphic N only for the LCA norm |
| 21 | power in the Laguerre expansion a_{nl,i} | k (`matrixelements.tex`), i | - | `k` (argument of `laguerre_coeff`), `i`, `j` in the loops | **i** (bra), **j** (ket) |
| 22 | central correlation function (operator 1 - ...) | f_c with a minus sign; g; h_c = g_c - 1 with g_c(0) = 0 (`new_radial.tex`) | g_c with a minus sign (2014), f_c (2021) | `central`; `min_central_*` = minus the function | **g_c**, g_c(0) = 1 for the hard core; the object in the integrals is -g_c |
| 23 | tensor, spin-isospin correlation function | f_{t tau}, f_{sigma tau}; f_t, f_s; t, s | f_{t tau}, f_{sigma tau} | `tensor`, `spinisospin`, suffixes `t`, `s` | **f_{t tau}, f_{sigma tau}** |
| 24 | labels of the correlation operators | superscripts p, q | p, q | `c`, `t`, `s`; `X`, `Y` in `kinenergy_iso_ob` | **c, t, s**, general: **x, y** (p is 13, q is 4) |
| 25 | expansion coefficients and exponent of a correlation function | b_lambda, b; c_i, a; a_lambda, b_lambda; a_lambda, a_c | thesis C.2: a_lambda, b | `get_*_pow` = a_lambda, `get_*_exp` = b | **a_lambda, b_x**, x = c, t, s |
| 26 | exponent divided by nu | B; e_x | - | `exp_c`, `expo`, `ex` | **B_x** in the manual, code unchanged |
| 27 | constants of hbar omega | a, b | a, b | `a`, `b` (`Settings`), `nu1`, `nu2` (constructors) | **a, b**, `a`, `b` |

## 5. Letters that mean several things now

| letter | meanings |
|---|---|
| k | (3), (5), (13), Laguerre power (21), third nucleon in the operator sums |
| q | (4), (13), label of the correlation operator (24), momentum transfer in the papers |
| l | relative orbital momentum, (1), (18), correlation operator l-hat |
| A | mass number, bra, (2) in `new_wigner.tex` and a momentum there |
| J | (4) and (6) |
| N | c.m. quantum number, neutron number, normalisation, powers of r in `new_kinetic.tex` |
| X | (15), (17), (24), recoupling coefficient in `new_msum.tex` |

## 6. Errors found while making the list

Fixed (comments and text only):
- `get_me12_factor` and `OrbitalTable`: the phase factor is i^a [1 + (-1)^a], not [1 - (-1)^a] (three headers, `projected_links.h`, `new_wigner.tex`). The code was right.
- `density_*_integrand3.h`, `wigner_iso_ob_integrand3.h`: the arguments `lA`, `lB` were described as l_p, l_q' of the master formula. They are l and l' of that formula (l_A and l_B here), the
  orbital momenta of R_nl in chi, which the correlation operators do not change. The code was right.
- `OrbitalTable::Multipole`: "on the side of A / B" was the opposite of `new_msum.tex`. Now said which chi and which L they belong to.

- Equation numbers in the code comments were those of the old `manual.tex` (its Eq. 56 is Eq. 49 of `manual_reorg.tex`). They are now labels of `manual/parts/`: `eq:ob_master`
  (the master formula, new), `eq:chi`, `eq:cm_mom_integral`, `ssec:cm_mom_integral`; sections by title.
- The header line `# nBlB` of `obmd` and `obwd` files printed nA, lA (fixed in #117). Without a selection both are -1-1, so no existing file of the drivers is wrong.

Fixed in the manual with step 3:
- `matrixelements_bis_code.tex` had R_{n l_p} in the "alternative approach" and l_p, l_q' as parameters of the integrand: now l_A, l_B.
- `onebody_momdistr.tex`: small slips (a missing plus sign in a phase, `2n!` for `2N!`, an upper limit N for N', indices of one coefficient). The master formula was right.

## 7. Work

Rename in this order, each step a pull request with unchanged output (`ctest`, `test_projected_links`, printed digits of `obmd` / `obwd`):
1. **done (#114)** code: `l` -> `lb` in `density_iso_ob3`, `wigner_iso_ob3`, their integrand classes and `projected_links`; `q` -> `p`, `l` -> `la` or `lb` in the callers of `density_ob_integrand_cf`; `kA`, `kB` -> `lpA`, `lpB`, and `k` -> `lp` in the T-diagonal terms of norm, rms and kinetic energy (5); labels instead of equation numbers. `density_ob_integrand_cf` keeps `l` for the order of its Bessel function in P, because it is used for both sides (`la` or `lb`). `manual/checks/*.py` follow with the manual (step 3);
2. **done (#115)** code: `1`, `2` -> `A`, `B` for bra and ket in the iso classes (8): `pcA`, `pcB`, `nA`, `lA`, `NA`, `mecA`, `doicA`, ...; `nu1`, `nu2` -> `a`, `b` (27). `1`, `2` stay for the two nucleons (`nucleus_iso`) and for plain numbering (`threej1`, `me1`, `rpow1`). Argument order A, B in `get()` of both integrand classes (#117; the Wigner one had B first);
3. **done (#189)** manual (`manual/parts`) and `manual/checks/*.py`: only the names changed, the derivations keep their steps. The columns "master formula", "derivation before it", `new_msum.tex` and `new_wigner.tex` above are therefore the names before the renaming (and still those of the old `manual.tex`). The swap of variables in front of the comparison with thesis Eq. D.37 is gone, one sentence gives the names of the thesis.

The reference classes for two-body quantities were renamed in #252: `density_rel` -> `lca::TripletRelativeDensity` (from three-nucleon states), `density_rel_integrand2` -> `lca::TripletRelativeIntegral`, `density_td` -> `lca::PairSumDensity` (sum over the pairs), `norm_tb` -> `lca::TwoBodyNorm`; files likewise (`triplet_relative_density.h`, ...). The pair-based one-body classes and `mainop.cpp` were removed (git tag `legacy-final`).
