# Work Log for PC-8713

1. **Duplicate & Literature Check:**
   - Searched GitHub issues for `PC-8713` (0 prior PC-8713 submissions; only unrelated search hit `#3086 [PC-90055]`) and for `Grothendieck` (checked `#4037` / `#3984` `PC-5544`, `#2842` `PC-4358`, and other open/closed issues).
   - Checked `accepted.json` and `commons_contributions.json`: 0 PC-8713 entries.
   - Inspected recent primary literature: Heilman–Jones–Malavolta (`arXiv:2610.10477v2`, `main.tex`), Bo Peng (`arXiv:2610.24417v1`, `main.tex`, `head-errors.tex`, `energy-errors.tex`, `tail.tex`, `parameters.tex`, `anc/`), Kias Henry (`zenodo.25123671`, `VERIFIED_CERTIFICATE_M1201.txt`, `champion_mixture.txt`, `grothendieck_upper_bound.tex` §1), plus Zenodo API metadata descriptions for Ali Uyar (`zenodo.24852153`, Dec 5, 2026) and Correia (`zenodo.25426249` v3.0, Dec 19, 2026).

2. **Discovery & Parameter Freeze:**
   - Explored modifications to Ren's 5-variable sign kernel $f(w, x_1..x_4) = \operatorname{sgn}(w + U(\sum_{i=1}^4 B(x_i)))$.
   - Found that shifting $w_U$ from $2$ to $37/20 = 1.85$ (keeping $w_B = 3/4, K_B = 6, K_U = 4$) and replacing degree-81 $P$ by degree-3 $P_G(z) = p_1 z - (1-p_1) z^3$ mixed with graded odd linear thresholds beats Henry's `1.77969919` record and Uyar's noted `1.77966027` Ren degree-403 ceiling.
   - Re-optimized the graded linear pool to 30 exact-rational components (2-term small-degree, 3-term strong-margin, and scaled monomial $\pm \frac{19}{20} z^m$) whose tails above $N = 1001$ are certified rigorously on closed complex annuli in `flint.acb` (or exact geometric majorants for monomials), reducing `tail_lin` from `4.19e-6` (initial 79-component pool containing resonant `1/2 z - 1/2 z^m` terms) to `<= 5.53906229e-7`.
   - Froze exact-rational parameters (`weight_den = 10^10`, exact sum `= 1`) into `certificate_params.json`.

3. **Self-Audit & Bug Fixes During Verification:**
   - Fixed missing factor of `4` in `zero_corr_b[k]` (accounting for the 4 symmetric single-coordinate excitations $k e_i$).
   - Fixed two-hump unimodal envelope factor (`1 -> 2`) in `varrho_j` when $x_0 \le \sqrt{r}$.
   - Replaced loose uniform $K_j(t,0)$ bound in `b_j` with actual certified $\ell^1$ sum of $|\widetilde V_j^{\mathrm{mid}}| + V_{\mathrm{rad}}$, dropping `E_analytic` from `0.447` to `5.326e-8`.
   - Tightened FFT forward error propagation via Parseval (`||e_R||_inf <= 1.1022e-12`), bumped iterative radix-2 butterfly constant from `48` to `100` to cover twiddle angle rounding $\le 51 u$ on $[-2\pi, 2\pi]$, and added explicit rounding terms for `e_zero_tot`, `e_eval_tot`, `Delta_f`, `Bd[d]`, `Ud[d]`, and outer sums.
   - Fixed `pi` precision inside `compute_certified_p` (recomputed `arb.pi()` inside `ctx.prec = 1536`) and scaled `psix` recurrence from `k=0`, eliminating wrapping blowup (`max_p_spot = 1.666e-15 << err_p_entry = 5.52524e-11`).
   - Replaced `Decimal` division in `fmt_floor`/`fmt_ceil` with exact integer floor/ceil scaling plus `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` assertion.
   - Removed duplicate `w_G` multiplication on `tail_G` (since `C4_tot = sum w_g C4_g` already includes `w_g`), and removed walltime from `SUMMARY_JSON` for deterministic output.
   - Tightened mixed-energy grid parameters (`L_0=40, N_F=1600, H_XE=1/256, A_XE=10, H_SE=1/64, Z_SE=12`), lowering float64 rounding overhead on `S_{0,4}(0.81)` from `84075.6` to `54974.3` and `C_4` from `501413` to `443756` (strictly keeping all analytic allowances tiny), crossing below `35593/20000 = 1.77965`.
   - Cleaned Proposition 1 in `proof.md` to use direct $t = 1$ tensor-power Gaussian coupling without extra padding.

4. **Independent Cross-Checks:**
   - Matched our Fourier engine on Peng's parameters across all `m = 1, 3, ..., 201` to `1.65e-10`.
   - Matched `C[1,0] = 0.9748862287`, `C[3,0] = 0.1555977083`, `C[0,3] = -0.0239085950` to 10/10 digits against an independent $s$-grid `erf`+$\phi(U)$ implementation.
   - Matched `H_{G,1}(t)` against $2 \times 10^6$-sample direct Monte Carlo at $t = 0.1, 0.3, 0.5, 0.7, 0.9$ within ~1 standard error.
   - Tested all 5 canonical partitions of `s = 4` in `build_bell_terms()` against central finite differences.
   - Cross-checked `S_{1,0}, S_{2,0}, S_{3,0}, S_{4,0}, S_{0,1}, S_{0,2}, S_{0,3}, S_{1,3}, S_{3,1}, S_{0,4}` at `r = 0.81` against up to $10^7$-sample direct Monte Carlo.

5. **Final Verification Run (Initial):**
   - `python3 -B verify.py | tee check_output.txt` exited `0` (4m51s), certifying `K_G(R) < 35593/20000 = 1.77965` (`ub <= 1.77964966210223`, margin `5.965e-07 > 0`).

6. **Revision 1 Fixes (Addressing Review on Issue #4124):**
   - **Parity fix in `step4_tail_C4`:** Changed local and scalar parity accumulation from `d * e` to `(d + 1) * e` (since both $B$ and $U$ are odd, $B^{(d)}(-x) = (-1)^{d+1} B^{(d)}(x)$ and $U^{(d)}(-s) = (-1)^{d+1} U^{(d)}(s)$), retaining the scalar `h` term, and added explicit parity self-checks for every local weight and scalar profile. Recomputed all $9 \times 14 = 126$ mixed-energy bounds $S_{p,s}(r)$ (tabulated in `proof.md` §5; e.g. $S_{0,3}(0.81) \le 109.941892$, $S_{1,3}(0.81) \le 1012.439047$, $S_{0,4}(0.81) \le 57236.932982$; diagnostic prints switched to `fmt_ceil`), raising $C_4$ from `443755.528542` to `448248.190689` ($C_{4,1} \le 448269.113242$, $C_{4,2} \le 454168.5921$) and $\mathrm{tail}_G$ from `0.000003737321745` to `0.000003775159075`. Cross-checked all 14 pairs at $r = 0.81$ via $1.5 \times 10^6$-sample Rao–Blackwellized MC and $S_{0,4}(0.81)$ via $6 \times 10^6$-sample exact-$Z$ MC ($51097.79 \pm 1201.94$ vs. central value `52276.84`, certified ceiling `57236.93`).
   - **Uniform weighted Hermite-grid bound (`compute_certified_p`):** Replaced the float64 three-term recurrence and strided spot-check with direct 1024-bit outward-rounded `flint.arb` computation of all $1002 \times 2561 = 2{,}566{,}122$ entries of `psix[k, v]` ($\max \mathrm{rad} \le 3.78750 \times 10^{-161}$), proving $|f - \psi_k(x_v)w_x(x_v)| \le 2u|f| + 2^{-1073} + r_{\max}$ uniformly across the entire grid (also checked on all 8 full rows in 1536-bit `arb`), deriving exact `err_p_entry` in `flint.arb` ($\le 5.0034 \times 10^{-12}$, `max_p_spot = 1.555e-15`), which lowered $E_{\mathrm{analytic}}$ from `5.3258186e-8` to `9.195679e-9`.
   - **Graph-head chunked-addition & initial-product rounding (`step3b_compute_HG_head`):** Evaluated all FFT propagation bounds directly in outward-rounded `flint.arb` including `fl(pu * p_mid)` rounding (`e_K0_l2`), float64 rounding in `max_pl2`, `8u` cross-terms in complex squaring, exact `eps_d2` for `d2_f` vs. `2*Delta`, exact `n_b[a]` count, `(1 + eta)^4` on `v_arr_err`, `inv_f_sum` on `V_l1_sum`, `gamma_{F+16}` on zero-node rounding, `gamma_{8N+16}` on polynomial evaluation, and explicit chunk counting (`n_chunks = 4752`, `m <= 64`, `gamma_acc = gamma_{4820}`, `inv_pvs = (1 - gamma_{4818})^{-1}`), giving `e_R_inf <= 1.1013e-12`, `e_fft <= 4.108336e-9`, and `E_head <= 1.3309585e-8`.
   - **Recomputed final bound:** `Gamma_lower >= 0.88264357394147`, `pi/(2*Gamma) <= 1.77964964926946` (`SUMMARY_JSON` 12-digit ceiling `1.779649649270`), still certifying `K_G(R) < 35593/20000 = 1.77965` (`margin = 6.191e-07 > 0`). Also verified `eps_t(64) < eps_t(40)` across all 9 radii and $0 \le h \le 8$.
