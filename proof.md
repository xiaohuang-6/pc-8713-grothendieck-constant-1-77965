# A Certified Upper Bound $K_G(\mathbb{R}) < 1.77965$ on the Real Grothendieck Constant

## Status and Scope

This is a **rigorous partial result** for `PC-8713` ("Exact real Grothendieck constant for bipartite XOR games"). It does **not** determine the exact value of $K_G(\mathbb{R})$, nor does it resolve whether $K_G(\mathbb{R})$ equals a known closed form. Instead, it establishes a new strictly certified rational upper bound

$$
K_G(\mathbb{R}) < \frac{35593}{20000} = 1.77965 \qquad \bigl(\text{verified interval ceiling } \le 1.77964964146181\bigr),
$$

strictly improving the prior certified upper-bound record $K_G(\mathbb{R}) < 1.779699192122820700 < 1.7797$ of Kias Henry (December 12, 2026, `zenodo.25123671`) by more than $4.9 \times 10^{-5}$, improving Bo Peng's certified upper bound $K_G(\mathbb{R}) < 44496791/25000000 = 1.77987164$ (`arXiv:2610.24417v1`) by more than $2.2 \times 10^{-4}$, improving Heilman–Jones–Malavolta's certified upper bound $K_G(\mathbb{R}) < 1.779893$ (`arXiv:2610.10477v2`) by more than $2.4 \times 10^{-4}$, and strictly breaking the fixed-$w_U=2$ degree-403 Fourier head ceiling $1.77966027$ noted for Ren's kernel in Ali Uyar's record (`zenodo.24852153`, December 5, 2026).

### Comparison Table of Certified Bounds

| Work / Reference | Year / ID | Kernel Family | Certified Bound | Verification Scope |
|---|---|---|---|---|
| Heilman–Jones–Malavolta | 2026 (`arXiv:2610.10477v2`) | $k=3$ graph thresholds + bivariate staircase ($M=681$) | $1.773 \le K_G(\mathbb{R}) < 1.779893$ | Full LaTeX read (`main.tex`) |
| Bo Peng | Oct 2026 (`arXiv:2610.24417v1`) | Ren 5-var ($w_U=2, K_U=4, w_B=3/4, K_B=6$, deg-81 $P$, $N=403$) | $K_G(\mathbb{R}) < 44496791/25000000 = 1.77987164$ | Full LaTeX + `anc/` read |
| Ali Uyar | Dec 5, 2026 (`zenodo.24852153`) | Improved lower & upper bounds (notes Ren deg-403 head ceiling $1.77966027$) | $1.77321150574 < K_G(\mathbb{R}) < 1.779706143292$ | Zenodo metadata description read (PDF not parsed) |
| Kias Henry | Dec 12, 2026 (`zenodo.25123671`) | Dual $k=3,5$ smooth-cutoff ($U(s)=s$) + 37 linear ($M=1201$) | $K_G(\mathbb{R}) < 1.779699192122820700 < 1.7797$ | `VERIFIED_CERTIFICATE_M1201.txt`, `champion_mixture.txt`, paper intro read |
| Du / Tiruviluamala (public candidates noted in `teorth/optimizationproblems` `10a.md`, Dec 2026) | Dec 2026 (non-refereed / pending independent replay) | Profile / renewal constructions | Reported $1.77966891$ / $1.7796664745$ | Public ledger metadata checked in review `#4497` |
| Correia (lower-bound record) | Dec 19, 2026 (`zenodo.25426249`, v3.0) | Lower bound | $K_G(\mathbb{R}) \ge 10^{12}/563515105477 > 1.774575322437057$ | Zenodo metadata description read |
| **This work** | Dec 2026 (`PC-8713`) | **5-var ($w_U=37/20, K_U=4, w_B=3/4, K_B=6$, deg-3 $P_G$) + 30 graded linear ($N=1001$)** | **$K_G(\mathbb{R}) < 35593/20000 = 1.77965$ ($\le 1.77964964146181$)** | Self-contained `verify.py` + `certificate_params.json` |

---

## 1. Problem Formulation and Transfer Theorem

Recall that the real Grothendieck constant $K_G(\mathbb{R})$ is the least $K \ge 1$ such that for every finite real matrix $M = (M_{ij}) \in \mathbb{R}^{m \times n}$,
$$
V(M) := \sup_{d \ge 1} \max_{x_i, y_j \in S^{d-1}} \left|\sum_{i,j} M_{ij}\langle x_i, y_j\rangle\right|
\le K \cdot \max_{\epsilon_i, \delta_j \in \{-1, 1\}} \left|\sum_{i,j} M_{ij}\epsilon_i\delta_j\right| =: K\,S(M).
$$
Equivalently, in bipartite XOR game language, the optimal quantum/vector bias over optimal classical bias equals $K_G(\mathbb{R})$ by Tsirelson's theorem.

We follow the Krivine–Naor–Regev Gaussian rounding transfer framework (Grothendieck 1953; Krivine 1979; Naor–Regev 2014; formulated in the exact notation of Peng `arXiv:2610.24417v1` and Henry `zenodo.25123671`).

### Definition (Admissible Rounding Mixture and Correlation Kernel)

Fix a finite probability distribution $\mu = \sum_{\alpha} w_\alpha \delta_{(f_\alpha, P_\alpha)}$ with $w_\alpha > 0$, $\sum_\alpha w_\alpha = 1$, where each component consists of:
1. An **odd real polynomial** $P_\alpha(z) = \sum_{d \ge 1\text{ odd}} p_{\alpha, d} z^d$ satisfying the $\ell^1$ contraction bound
   $$\|P_\alpha\|_1 := \sum_{d} |p_{\alpha, d}| \le 1,$$
2. An **odd measurable Boolean function** $f_\alpha : \mathbb{R}^{r_\alpha} \to \{-1, 1\}$ (with $r_\alpha = 1$ for linear thresholds and $r_\alpha = 5$ for our graph kernel).

For each component $\alpha$, let $(W, W')$ be jointly standard Gaussian with covariance $\mathbb{E}[WW'] = P_\alpha(t)$ and let $(X_i, X_i')$ ($i = 1, \dots, r_\alpha - 1$) be i.i.d. pairs of standard Gaussians independent of $(W, W')$ with covariance $\mathbb{E}[X_i X_i'] = -t$ (for any $t \in [-1, 1]$). Define the normalized correlation kernel
$$
H_\alpha(t) := \frac{\pi}{2}\,\mathbb{E}\bigl[f_\alpha(W, X)\,f_\alpha(W', X')\bigr],
\qquad
H_\mu(t) := \sum_\alpha w_\alpha H_\alpha(t).
$$
By expanding $f_\alpha$ in the orthonormal probabilists' Hermite basis $\psi_n(x) = \mathrm{He}_n(x)/\sqrt{n!}$:
$$
f_\alpha(w, x) = \sum_{j \ge 0} \sum_{\beta \in \mathbb{N}_0^{r_\alpha - 1}} A^{(\alpha)}_{j, \beta}\,\psi_j(w)\prod_{i=1}^{r_\alpha - 1}\psi_{\beta_i}(x_i),
$$
Mehler's identity gives the absolutely convergent power series on $[-1, 1]$:
$$
H_\alpha(t) = \frac{\pi}{2}\sum_{j, \beta} \bigl(A^{(\alpha)}_{j, \beta}\bigr)^2 P_\alpha(t)^j (-t)^{|\beta|}
= \sum_{\substack{n \ge 1 \\ n\text{ odd}}} c_n(\alpha)\,t^n,
$$
where oddness of $f_\alpha$ and $P_\alpha$ kills all even powers of $t$, and $\sum_{j, \beta} (A^{(\alpha)}_{j,\beta})^2 = \mathbb{E}[f_\alpha^2] = 1$. Thus $H_\mu(t) = \sum_{n \ge 1\text{ odd}} c_n(\mu)\,t^n$ with $c_n(\mu) = \sum_\alpha w_\alpha c_n(\alpha)$ and $\sum_{n\text{ odd}} |c_n(\mu)| \le \frac{\pi}{2}$.

### Proposition 1 (Transfer Theorem)

Suppose $\mu$ is an admissible finite rounding mixture as above and
$$
\Gamma(\mu) := c_1(\mu) - \sum_{\substack{n \ge 3 \\ n\text{ odd}}} |c_n(\mu)| > 0.
$$
Then $K_G(\mathbb{R}) \le \dfrac{\pi}{2\,\Gamma(\mu)}$.

*Proof.* Let $M \in \mathbb{R}^{m \times n}$ and $x_i, y_j \in S^{d-1}$ be arbitrary. For each component $\alpha$ with $P_\alpha(z) = \sum_{d \ge 1\text{ odd}} p_{\alpha, d} z^d$ and $\|P_\alpha\|_1 \le 1$, take i.i.d. standard Gaussian tensors $g_d$ on $(\mathbb{R}^d)^{\otimes d}$, independent standard Gaussian vectors $h_1, \dots, h_{r_\alpha - 1} \in \mathbb{R}^d$, and independent scalar Gaussians $Z_i, \widetilde Z_j \sim \mathcal{N}(0, 1)$, and set
$$
W_i^{(\alpha)} = \sum_{d\text{ odd}} \sqrt{|p_{\alpha,d}|}\,\bigl\langle g_d, x_i^{\otimes d}\bigr\rangle + \sqrt{1 - \|P_\alpha\|_1}\,Z_i,
\qquad
\widetilde W_j^{(\alpha)} = \sum_{d\text{ odd}} \operatorname{sgn}(p_{\alpha,d})\sqrt{|p_{\alpha,d}|}\,\bigl\langle g_d, y_j^{\otimes d}\bigr\rangle + \sqrt{1 - \|P_\alpha\|_1}\,\widetilde Z_j,
$$
and $X_{i,r}^{(\alpha)} = \langle h_r, x_i\rangle$, $\widetilde X_{j,r}^{(\alpha)} = -\langle h_r, y_j\rangle$ ($r = 1, \dots, r_\alpha - 1$). Because $\|x_i^{\otimes d}\|_2 = \|y_j^{\otimes d}\|_2 = 1$ and $\sum_d |p_{\alpha,d}| + (1 - \|P_\alpha\|_1) = 1$, every $W_i^{(\alpha)}, \widetilde W_j^{(\alpha)}, X_{i,r}^{(\alpha)}, \widetilde X_{j,r}^{(\alpha)}$ is $\mathcal{N}(0, 1)$, the $(W, \widetilde W)$ family is independent of $(X, \widetilde X)$, and for every pair $(i, j)$,
$$
\mathbb{E}\bigl[W_i^{(\alpha)} \widetilde W_j^{(\alpha)}\bigr] = \sum_{d\text{ odd}} p_{\alpha,d}\langle x_i, y_j\rangle^d = P_\alpha\bigl(\langle x_i, y_j\rangle\bigr),
\qquad
\mathbb{E}\bigl[X_{i,r}^{(\alpha)} \widetilde X_{j,r}^{(\alpha)}\bigr] = -\langle x_i, y_j\rangle.
$$
Defining random signs $\epsilon_i = f_\alpha(W_i^{(\alpha)}, X_i^{(\alpha)})$ and $\delta_j = f_\alpha(\widetilde W_j^{(\alpha)}, \widetilde X_j^{(\alpha)})$ with $\alpha \sim \mu$ gives
$$
\mathbb{E}\!\left[\sum_{i,j} M_{ij}\epsilon_i\delta_j\right]
= \frac{2}{\pi}\sum_{i,j} M_{ij} H_\mu\bigl(\langle x_i, y_j\rangle\bigr)
= \frac{2}{\pi}\sum_{\substack{n \ge 1 \\ n\text{ odd}}} c_n(\mu)\sum_{i,j} M_{ij}\langle x_i, y_j\rangle^n,
$$
where the series interchange is justified by Fubini's theorem since $\sum_{n\text{ odd}} |c_n(\mu)| \le \frac{\pi}{2}$ (we certify $c_1(\mu) \le \frac{\pi}{2}$ and $\sum_{n \ge 3\text{ odd}} |c_n(\mu)| < \infty$). For every $n \ge 1$, the tensor powers $x_i^{\otimes n}, y_j^{\otimes n}$ are unit vectors in $(\mathbb{R}^d)^{\otimes n}$ with $\langle x_i^{\otimes n}, y_j^{\otimes n}\rangle = \langle x_i, y_j\rangle^n$, so $\bigl|\sum_{i,j} M_{ij}\langle x_i, y_j\rangle^n\bigr| \le V(M)$. Hence
$$
S(M) \ge \mathbb{E}\!\left[\sum_{i,j} M_{ij}\epsilon_i\delta_j\right]
\ge \frac{2}{\pi}\left(c_1(\mu)\sum_{i,j} M_{ij}\langle x_i, y_j\rangle - \sum_{\substack{n \ge 3 \\ n\text{ odd}}} |c_n(\mu)|\,V(M)\right).
$$
Taking the supremum over $d \ge 1$ and $x_i, y_j \in S^{d-1}$ (replacing $y_j$ by $-y_j$ if needed so the sum attains $\bigl|\sum M_{ij}\langle x_i, y_j\rangle\bigr|$) yields
$$
S(M) \ge \frac{2}{\pi}\,\Gamma(\mu)\,V(M),
$$
so $V(M) \le \dfrac{\pi}{2\,\Gamma(\mu)}\,S(M)$ for every finite real matrix $M$. $\square$

*(Remark on exact sign convention: in Henry `zenodo.25123671`, $H_\mu$ is divided by $\pi/2$, so Henry's certified margin $0.561892708849972858$ corresponds to $\frac{2}{\pi}\Gamma(\mu)$ in our convention, and $K_G(\mathbb{R}) \le (\frac{2}{\pi}\Gamma(\mu))^{-1} = \frac{\pi}{2\Gamma(\mu)}$.)*

---

## 2. Explicit Exact-Rational Certificate (`certificate_params.json`)

Our admissible mixture $\mu$ at cutoff degree $N = 1001$ uses denominator $D = 10^{10}$ and comprises **32 components** (all weights strictly positive rational integers over $10^{10}$ summing to $1$ exactly in $\mathbb{Q}$):

### 2.1 Five-Variable Graph Kernel ($k = 4$, 2 components, total weight $w_G = 9995720673/10^{10} = 0.9995720673$)

Following the five-variable architecture of Ren (2026) and Peng (`arXiv:2610.24417v1`), define
$$
B(x) = \ell x + \sum_{l=1}^{6} b_l \sin(w_B l x),
\qquad
U(s) = s + \sum_{l=1}^{4} a_l \sin(w_U l s),
\qquad
f_G(w, x_1, x_2, x_3, x_4) = \operatorname{sgn}\!\Bigl(w + U\Bigl(\sum_{i=1}^{4} B(x_i)\Bigr)\Bigr).
$$
Crucially, whereas Ren (2026) and Peng (`arXiv:2610.24417v1`) fix $w_U = 2$ with a degree-81 preprocessing polynomial $P_{\mathrm{ren}}$, we replace $w_U = 2$ by **$w_U = 37/20 = 1.85$** and use **only degree-3** preprocessing polynomials $P_G(z) = p_1 z - (1 - p_1) z^3$ (which keeps $C_4 = \|D^4 H_G\|_{L^2(\mathbb{T})}$ small and enables the mixture to surpass Uyar's $1.77966027$ ceiling for Ren's kernel):

- Frequencies: $w_B = 3/4$, $w_U = 37/20$.
- Linear slope: $\ell = 863567/1000000$.
- Inner sine coefficients $(b_1, \dots, b_6) \times 10^6$: $(-1836359,\; 416675,\; -142450,\; 49247,\; -15376,\; 3844)$.
- Outer sine coefficients $(a_1, \dots, a_4) \times 10^6$: $(-150764,\; 85334,\; -37869,\; 15835)$.
- Note: $A_* := \sum_{l=1}^4 |a_l| = 289802/10^6 = 0.289802$, $D := 4\sum_{l=1}^6 |b_l| = 9855804/10^6 = 9.855804$, $\sigma^2 = 4\ell^2$.
- Two graph components (both odd with $\|P_G\|_1 = 1$):
  1. $P_{G,1}(z) = \frac{1811}{2000} z - \frac{189}{2000} z^3$, weight $9706023121/10^{10}$.
  2. $P_{G,2}(z) = \frac{1813}{2000} z - \frac{187}{2000} z^3$, weight $289697552/10^{10}$.

### 2.2 Graded Linear Thresholds (30 components, total weight $w_{\mathrm{lin}} = 4279327/10^{10} = 0.0004279327$)

Each linear component uses $r_\alpha = 1$, $f_i(w) = \operatorname{sgn}(w)$, and an odd rational polynomial $P_i(z)$ with $\|P_i\|_1 \le 1$. By Grothendieck's identity,
$$
H_i(z) = \arcsin(P_i(z)),
$$
whose Taylor series coefficients through degree $N = 1001$ are computed outward-rounded in `flint.arb_poly` via quadratically convergent Newton iteration for $y = (1 - P_i(z)^2)^{-1/2} \bmod z^N$ followed by term-by-term integration of $P_i'(z) y(z)$. All 30 polynomials belong to three clean families:
- 3 binomial degree-3 polynomials $p_1 z - (1 - p_1) z^3$ ($p_1 \in \{1/25, 2/25, 49/50\}$),
- 24 trinomial strong-margin polynomials $p_1 z - p_3 z^3 \pm p_m z^m$ ($p_1 + p_3 + p_m = 1$, $5 \le m \le 65$, including $m = 61$),
- 3 pure scaled monomials $+\frac{19}{20} z^{17}$, $+\frac{9}{10} z^{65}$, and $-\frac{9}{10} z^{73}$ (exact closed-form series tail).

---

## 3. Certified Linear Tail Bounds (Step 2)

For each linear component $P_i$ with $\|P_i\|_1 \le 1$, we prove an outward-rounded upper bound on $\sum_{n > N,\, n\text{ odd}} |[z^n] \arcsin(P_i(z))|$ in `certify_linear_tail`:

- **Case 1 (pure monomial $P_i(z) = c z^m$, $|c| < 1$).** Expanding $\arcsin(u) = \sum_{r=0}^\infty a_r u^{2r+1}$ with $a_r = \frac{(2r)!}{4^r (r!)^2 (2r+1)} \le \frac{1}{2r+1}$, let $r_0$ be the least integer with $m(2r_0+1) > N$. Splitting at $r_{\mathrm{end}} = r_0 + 400$ yields
  $$
  \sum_{m(2r+1) > N} a_r |c|^{2r+1}
  \le \sum_{r=r_0}^{r_{\mathrm{end}}-1} a_r |c|^{2r+1}
  + \frac{|c|^{2 r_{\mathrm{end}} + 1}}{(2 r_{\mathrm{end}} + 1)(1 - |c|^2)}.
  $$
  Both terms are evaluated outward-rounded in `flint.arb`.

- **Case 2 (general odd $P_i$ with $\|P_i\|_1 \le 1$).**
  - For every $|z| < 1$, since $P_i$ is nonconstant, $|P_i(z)| \le \sum_d |p_{i,d}| |z|^d < \|P_i\|_1 \le 1$, so $1 - P_i(z)^2 \ne 0$.
  - On the closed annulus $1 \le |z| \le R_i$ (for an explicit candidate $R_i > 1$), conjugate symmetry $P_i(\bar z) = \overline{P_i(z)}$ reduces nonvanishing of $1 - P_i(z)^2$ to $\theta \in [0, \pi]$. Adaptive binary bisection covers $[1, R_i] \times [0, \pi]$ with polar interval boxes $(r_{\mathrm{ann}}, \Theta_k)$ evaluated via `acb_eval_poly_polar` (avoiding rectangular wrapping). Confirming $\inf |1 - P_i(z)^2| > 0$ on every box proves by compactness that $1 - P_i(z)^2 \ne 0$ on an open disk $|z| < R_i + \varepsilon$, so $H_i'(z) = P_i'(z)(1 - P_i(z)^2)^{-1/2}$ is holomorphic there (branch fixed by $H_i'(0) = P_i'(0)$).
  - Covering the boundary circle $|z| = R_i$, $\theta \in [0, \pi]$ by adaptive bisection yields a certified upper bound $M_i' \ge \max_{|z|=R_i} |P_i'(z)| / \sqrt{|1 - P_i(z)^2|}$.
  - Cauchy's estimate gives $|[z^{n-1}] H_i'(z)| \le M_i' R_i^{-(n-1)}$, so $|[z^n] H_i(z)| \le \frac{M_i' R_i}{n} R_i^{-n}$. Summing over odd $n \ge N + 2$ yields
    $$
    \sum_{\substack{n \ge N+2 \\ n\text{ odd}}} |[z^n] H_i(z)|
    \le \frac{M_i' R_i}{N + 2} \sum_{j=1}^\infty R_i^{-(N+2j)}
    = \frac{M_i' R_i}{(N + 2)(R_i^2 - 1)}\,R_i^{-N}.
    $$

Across all 30 linear components, `verify.py` certifies $\min_i R_i = 1.0014443367861534$ (the singular radius $(10/9)^{1/73}$ of the monomial $-\frac{9}{10} z^{73}$, handled via its closed-form series tail rather than annulus bisection) and
$$
\mathrm{tail}_{\mathrm{lin}} := \sum_i w_i \sum_{\substack{n > N \\ n\text{ odd}}} |[z^n] H_i(z)| \le 0.00000055390623.
$$

---

## 4. Certified Graph-Kernel Head Through Degree $N = 1001$ (Step 3)

### 4.1 Fourier Factorization and Zero-Node Correction

Set $S = \sum_{i=1}^4 B(X_i)$, $A(s) = U(s) - s = \sum_{l=1}^4 a_l \sin(w_U l s)$, and $c = \sqrt{2/\pi}$. Writing the conditional Hermite coefficients of $\operatorname{sgn}(W + U(s))$ as
$$
q_j(s) = c\,i^{j-1}\int_{\mathbb{R}} \frac{\phi(u)\,u^{j-1}}{\sqrt{j!}}\,e^{ius}\,du \quad (j \ge 1),
\qquad q_0(s) = \operatorname{erf}\!\bigl(s/\sqrt{2}\bigr),
$$
where $\phi(u) = e^{-u^2/2}/\sqrt{2\pi}$, we truncate the phase expansion of $e^{iuA(s)}$ at order $M_{\mathrm{ph}} = 49$:
$$
q_j^{[M_{\mathrm{ph}}]}(s) = \sum_{m=0}^{M_{\mathrm{ph}}} \frac{A(s)^m}{m!}\,q_j^{(m)}(s).
$$
Expanding $\frac{1}{m!} (i A(s))^m = \sum_k r_{m,k} e^{i w_U k s}$ in exact rational arithmetic (`exact_laurent_r_mk`) expresses the Fourier weight $\widetilde V_j(u)$ explicitly as a finite sum of shifted Hermite–Gaussian terms:
$$
\widetilde V_j(u) = \sum_{m=0}^{M_{\mathrm{ph}}}\sum_k r_{m,k}\,\frac{(u - w_U k)^{j+m-1}}{\sqrt{j!}}\,\phi(u - w_U k),
$$
with the $(m=0, k=0)$ term at $j=0$ interpreted as $\phi(u)/u$ (since $r_{0,0}=1$ and $r_{0,k}=0$ for $k\ne 0$). Writing $p_k(u) = \mathbb{E}[\psi_k(X) e^{iuB(X)}] \cdot i^{-k}$ (real, even for even $k$, odd for odd $k$, with sign factor $(-1)^{\lfloor k/2\rfloor}$), the discretized lattice sum on $u_n = n\Delta$ ($\Delta = 2\pi/L$, $L = 40$, $|n| \le F = 768$) gives
$$
\frac{\pi}{2}\sum_{j, \beta} \widetilde A_{j,\beta}^2 P_G(z)^j (-z)^{|\beta|}
= \sum_{a,b} \widetilde C_{a,b}\,P_G(z)^a (-z)^b,
$$
where $\widetilde C_{a,b}$ aggregates $4\Delta^2 \sum_{1 \le n_1, n_2 \le F} \widetilde V_a(u_{n_1})\widetilde V_a(u_{n_2}) [z^b] K_{n_1, n_2}(z)^4$ (with $K_{n_1,n_2}(z) = \sum_{k=0}^N p_k(u_{n_1}) p_k(u_{n_2}) z^k$, keeping only odd $a+b \le N$ by parity since $\widetilde V_a$ has parity $(-1)^{a-1}$ and $p_k$ has parity $(-1)^k$).

At the $n = 0$ node ($u = 0$):
- For odd $a \ge 1$ and $b = 0$: $p_0(0)^4 = 1$, $p_k(0) = 0$ ($k \ge 1$), and $z_a := \Delta \widetilde V_a(0)$ is evaluated directly in 192-bit `flint.arb` (only $m=0,k=0$ contributes for $a=1$, giving $\phi(0)$, and all $k \ne 0$ terms contribute for odd $a \ge 1$). This adds $2\alpha_a z_a + z_a^2$ to $\widetilde C_{a,0}$, where $\alpha_a = 2\Delta\sum_{n=1}^F \widetilde V_a(u_n) p_0(u_n)^4$.
- For $a = 0$ and odd $b = k \ge 1$: $\lim_{u \to 0} \widetilde V_0(u) \prod_{i=1}^4 p_{\beta_i}(u)$ is nonzero only for the **4** single-coordinate excitations $\beta = k e_i$ ($i = 1,2,3,4$), where all $m \ge 1$ terms vanish and $(m=0,k=0)$ yields $t_k := \Delta \phi(0) p_k'(0)$, with
  $$p_k'(0) = \ell\,\mathbf{1}_{k=1} + \frac{1}{\sqrt{k!}}\sum_{l=1}^{6} b_l (w_B l)^k e^{-(w_B l)^2/2}$$
  (note the factor $(-1)^{\lfloor k/2\rfloor}$ cancels identically against $\operatorname{Im} \mathbb{E}[\psi_k(X) e^{i\omega X}] = (-1)^{(k-1)/2} \frac{\omega^k}{\sqrt{k!}} e^{-\omega^2/2}$). Accounting for all **4** coordinates adds $4(2\eta_k t_k + t_k^2)$ to $\widetilde C_{0,k}$ before applying the $(-1)^k = -1$ sign flip, where $\eta_k = 2\Delta\sum_{n=1}^F \widetilde V_0(u_n) p_0(u_n)^3 p_k(u_n)$.

*(All signs and factors were independently cross-checked to 10/10 digits against a separate $s$-grid `erf`+$\phi(U)$ engine for $C_{1,0}, C_{3,0}, C_{0,3}$, and against a $2 \times 10^6$-sample direct Monte Carlo simulation at $t = 0.1, 0.3, 0.5, 0.7, 0.9$.)*

### 4.2 Analytic Head Error Budget (Step 3a)

With $M_{\mathrm{ph}} = 49$, $L = 40$, $F = 768$, $h_x = 1/128$, $A_x = K_x h_x = 20$ ($K_x = 2560$), $y_x = 1/8$, $t = 99/100$, $a_t = 1+t$, $C_t = (1-t^2)^{-1/4}$, and $\beta = 1/3$, we verify every analytic allowance in outward-rounded `flint.arb` (following Appendix A of Peng `arXiv:2610.24417v1`):

1. **Phase truncation $\delta_{\mathrm{ph}}$:** Taylor's theorem on $e^{iuA(s)}$ gives $\sup_s |q_j(U(s)) - q_j^{[M_{\mathrm{ph}}]}(s)| \le e_j = \frac{c A_*^{M_{\mathrm{ph}}+1}\mathbb{E}|Z|^{j+M_{\mathrm{ph}}}}{(M_{\mathrm{ph}}+1)!\sqrt{j!}}$, and Bessel's inequality gives $\delta_{\mathrm{ph}} = (\sum_{j=0}^N e_j^2)^{1/2} \le 10^{-15}$.
2. **Fourier lattice aliasing $\alpha_j$:** Writing $S = G + R$ with $G \sim \mathcal{N}(0, \sigma^2)$, $|R| \le D$, $C = \frac{\beta D^2}{2a_t(1-\beta)}$, $\kappa = \frac{\beta}{a_t + 2\beta\sigma^2}$, $c_L = \frac{\kappa L^2}{2}$, $\mu = \sqrt{\frac{\beta\sigma^2}{2a_t}}$, verifying $2 e^{-3c_L} < 1$, Poisson summation plus the complex Mehler bound gives
   $$\alpha_0 = \frac{2 K_0'(t,0)(D+\sigma+\mu L)e^{C-c_L}}{1 - 2e^{-3c_L}}, \qquad \alpha_j = \frac{2 K_j(t,0)e^{C-c_L}}{1 - e^{-3c_L}} \quad (j \ge 1).$$
3. **Frequency cutoff $\varrho_j$:** Directly from the shifted Laurent expansion, for each $(m, k)$ and $r = j + m - 1$, let $x_0 = (F+1)\Delta - w_U k$.
   - For $r = -1$ ($j=m=k=0$, $x_0 > 1$): $\Delta\sum_{n \ge 0} \frac{e^{-(x_0+n\Delta)^2/2}}{x_0+n\Delta} \le \Delta \frac{e^{-x_0^2/2}}{x_0} + \frac{e^{-x_0^2/2}}{x_0^2}$.
   - For $r \ge 0$ and $x_0 > \sqrt{r}$: $f_r(x) = x^r e^{-x^2/2}$ is decreasing on $[x_0, \infty)$ and $-(\frac{x}{x^2-r} f_r(x))' = (1 + \frac{x^2+r}{(x^2-r)^2}) f_r(x) > f_r(x)$, yielding $\Delta\sum_{n\ge 0} f_r(x_0+n\Delta) \le \Delta f_r(x_0) + \frac{x_0}{x_0^2 - r} f_r(x_0)$.
   - For $r \ge 0$ and $x_0 \le \sqrt{r}$: the symmetric envelope $|x|^r e^{-x^2/2}$ has two monotone humps of peak $r^{r/2} e^{-r/2}$, yielding $\Delta\sum_{n\in\mathbb{Z}} f_r(x_0+n\Delta) \le 2\Delta r^{r/2} e^{-r/2} + \int_{-\infty}^\infty |x|^r e^{-x^2/2}\,dx$.
   Summing over $(m, k)$ with factor $2c / (\sqrt{2\pi j!})$ gives $\varrho_N \le 1.49682 \times 10^{-10}$.
4. **Spatial lattice & cutoff errors $e_{x,N}, t_{x,N}$:** No binning is used. Using $D_N(y_x) = \sum_{r=0}^N \binom{N}{r} \frac{y_x^{2r}}{r!} \le e^{N y_x^2}$ and $B_{\mathrm{im}} = |\ell| y_x + \sum_{l=1}^6 |b_l|\sinh(w_B l y_x)$, strip quadrature and Mehler decay give
   $$e_{x,N} = \frac{2 e^{N y_x^2/2 + y_x^2/2 + F\Delta B_{\mathrm{im}}}}{e^{2\pi y_x/h_x} - 1}, \qquad t_{x,N} = C_t t^{-N/2}\sqrt{a_t}\,\operatorname{erfc}\!\left(\frac{A_x}{\sqrt{2a_t}}\right).$$
5. **Propagation to Hermite array error $\delta_{\mathrm{tot}}$ and $E_{\mathrm{analytic}}$:** Setting $\eta = \sqrt{N+1}(e_{x,N} + t_{x,N} + \mathrm{err}_{p})$, $\tau_\eta = (1+\eta)^4 - 1$, and using the actual certified $\ell^1$ sum $b_j = 2c\Delta\tau_\eta (1 - \gamma_{F+2})^{-1} \sum_{n=1}^F (|\widetilde V_j^{\mathrm{mid}}(u_n)| + V_{\mathrm{rad},j,n})$ (inflated for float64 summation rounding), plus the float64 profile error $v_{\mathrm{arr}} = 2c\Delta\sqrt{F}\,\mathrm{err}_{V,\ell^2}(1+\eta)^4$ (valid because $\|p_{\mathrm{mid}}(u_n)\|_2^4 \le (1 + \eta)^4$), we set
   $$\delta_{\mathrm{tot}} = \delta_{\mathrm{ph}} + \left(\sum_{j=0}^N (\alpha_j + \varrho_j + b_j)^2\right)^{1/2} + v_{\mathrm{arr}}, \qquad E_{\mathrm{analytic}} = \frac{\pi}{2}\,\delta_{\mathrm{tot}}(2 + \delta_{\mathrm{tot}}).$$
   Since $\|A\|_2 \le 1$ and $\|P_G\|_1 \le 1$, $\sum_{n\text{ odd}\le N} |c_n(H_G) - c_n(\widetilde H_G)| \le \frac{\pi}{2}\sum_{j,\beta} |A_{j,\beta}^2 - \widetilde A_{j,\beta}^2| \le \frac{\pi}{2}\|A-\widetilde A\|_2\|A+\widetilde A\|_2 \le E_{\mathrm{analytic}}$.

### 4.3 Certified Floating-Point Error Analysis (Steps 3b–3c)

To achieve high speed while keeping the entire error budget rigorous, `verify.py` uses explicit IEEE-754 binary64 arithmetic ($u = 2^{-53}$) paired with proved forward error bounds in `flint.arb`:

1. **$\widetilde V_j(u_n)$ (`V_rad`) — uniform binary-exponent scaled interval recurrence and closed-form far-tail bound:** Across the $393 \times 768 = 301{,}824$ shift pairs $(k, n)$ ($k \in [-196, 196]$, $n \in [1, 768]$), let $x_a := n\Delta - w_U k$ and $x_{\mathrm{fl}} := \mathrm{fl}(\mathrm{fl}(n\Delta_f) - \mathrm{fl}(w_{U,f} k))$. Using exact `flint.arb` conversion ceilings (`man_exp()` bit-shifts) for $\mathrm{rad}(\Delta_f) = |\Delta_f - \Delta|$ and $\mathrm{rad}(w_{U,f}) = |w_{U,f} - w_U|$ together with IEEE-754 outward `nextafter` arithmetic (`_up_add`, `_up_mul`, `_up_div`), define
   $$\delta x := \bigl(n\,\mathrm{rad}(\Delta_f) + |k|\,\mathrm{rad}(w_{U,f}) + 4u(|u_f| + |k|\,|w_{U,f}| + |x_{\mathrm{fl}}|)\bigr)_\uparrow, \qquad x_{\mathrm{lo}} := \max\bigl((|x_{\mathrm{fl}}| - \delta x)_\downarrow, 0\bigr), \quad x_{\mathrm{hi}} := (|x_{\mathrm{fl}}| + \delta x)_\uparrow.$$
   (Previously, unscaled float64 `base` and `exp_hi` underflowed to `0.0` at `269,793` pairs — e.g. at $n=246, j=1001, k=0$, where the exact shifted contribution is $5.8464 \times 10^{-25}$, and worst at $n=281, j=1001, k=3$ with $-2.0691 \times 10^{-24}$ — and became subnormal at `796` pairs.) We partition the grid at $X_{\mathrm{cut}} = 50$ (noting $X_{\mathrm{cut}}^2 = 2500 > N + M_{\mathrm{ph}} - 1 = 1049$):
   - *Far tail ($x_{\mathrm{lo}} \ge 50$, `260,315` pairs):* Since $|x_a| \ge x_{\mathrm{lo}} \ge 50 > \sqrt{m+j-1}$, every $x^{m+j-1} e^{-x^2/2}$ is strictly decreasing on $[50, \infty)$; for $1 \le j \le N$, $50^{j-1}/\sqrt{j!}$ increases strictly in $j$ (as $50/\sqrt{j+1} > 1$); and $\sum_k |r_{m,k}| \le A_*^m/m!$ gives $\sum_{m=0}^{M_{\mathrm{ph}}} \sum_k |r_{m,k}| 50^m \le e^{50 A_*}$ ($50 A_* = 14.4901$). Hence for every $n \in [1, F]$ combined across all far-tail $k$,
     $$\left|\sum_{k:\,x_{\mathrm{lo}}\ge 50}\text{term}(k,n,j)\right| \le \begin{cases} e^{50 A_*}\phi(50)/50 \le 2.12231 \times 10^{-539}, & j = 0, \\ e^{50 A_*}\frac{50^{N-1}}{\sqrt{N!}}\phi(50) \le 4.93450 \times 10^{-124}, & 1 \le j \le N. \end{cases}$$
     Both bounds are evaluated in `flint.arb` and converted upward via `man_exp()` (`arb_pos_upper_f`, yielding $2^{-1074} \approx 4.94 \times 10^{-324}$ when below `DBL_MIN`).
   - *Active region ($x_{\mathrm{lo}} < 50$, `119` values of $k$, `41,509` pairs):* For every active $(k, n)$ pair, `verify.py` verifies in 256-bit `flint.arb` that $|x_{\mathrm{fl}} - x_a| \le \delta x$ and $x_{\mathrm{lo}} \le |x_a|, |x_{\mathrm{fl}}| \le x_{\mathrm{hi}}$ (with $\min x_{\mathrm{lo}} > 4.4 \times 10^{-4}$), and initializes $\phi(x_a)$ and $\phi_{\mathrm{hi}}(x_{\mathrm{lo}}) \ge \phi(x_{\mathrm{lo}})$ directly in 256-bit `flint.arb` (asserting $\mathrm{rad}(\phi(x_a)) \le u\,\mathrm{lower}(\phi(x_a))$), scaled via exact `man_exp()` bit-shifts into $(b_m, b_e)$ and $(b_{h,m}, b_{h,e})$ with $b_m \in [0.5, 1)$ and $|b_m 2^{b_e} - \phi(x_a)| \le 4u\,b_{h,m} 2^{b_{h,e}}$. All nonzero $r_{m,k}$ satisfy $|r_{m,k}| \ge 1.765 \times 10^{-166}$ (no subnormals) and $|\mathrm{fl}(r_{m,k}) - r_{m,k}| \le u|r_{m,k}|$ is asserted in `arb`. Powers $x_{\mathrm{fl}}^m$ ($m \le 49$) are asserted within $[10^{-200}, 10^{200}]$, giving $|p_k - P_k(x_a)| \le e_{p_k} := \gamma_{2M_{\mathrm{ph}}+6} P_{k,\mathrm{hi}} + P'_{k,\mathrm{hi}}\delta x + 2\cdot\mathrm{len}(ml)\cdot 2^{-1074}$ (and analogously for $j=0$ with exact $1/x$ shift bound $\delta x / x_{\mathrm{lo}}^2$); calling exact `np.frexp` on $p_k$ (and $p_{k,0}$) ensures $|p_{k,m}| \in [0.5, 1)$ (or $0$). Along $j = 1, \dots, N$, the recurrence $c_m \leftarrow c_m \cdot (x_{\mathrm{fl}}/\sqrt{j})$ and outward upper recurrence $c_{h,m} \leftarrow (c_{m1,m}\cdot x_{\mathrm{hi}})_\uparrow$ with $c_{m1,m} = (c_{h,m}\cdot (1/\sqrt{j})_\uparrow)_\uparrow$ are renormalized by exact `np.frexp` every 16 steps (asserting $|c_m|, c_{h,m} \in [10^{-150}, 10^{150}]$ — zero subnormals, zero overflow), yielding scaled factor error $e_c(j) = \gamma_{3j+4} c_h(j) + (j-1) c_{m1}(j)\delta x$ and final `ldexp` entry error (with $\eta_{\mathrm{half}} = 2^{-1074} > 2^{-1075}$ covering round-to-nearest-even subnormal/underflow at conversion back to binary64)
     $$2^{-1074} + u(P_{k,\mathrm{hi}} + e_{p_k})(c_h(j) + e_c(j)) + e_{p_k} c_h(j) + (P_{k,\mathrm{hi}} + e_{p_k}) e_c(j).$$
     Both $V_{\mathrm{abs}}$ (bounding $\sum_k |\mathrm{val}_k|$) and $V_{\mathrm{rad}}$ are accumulated outward via `np.nextafter`, plus cross-$k$ summation error $\gamma_{K_{\mathrm{act}}+2} V_{\mathrm{abs}} + K_{\mathrm{act}} 2^{-1074}$ and the far-tail terms. The Frobenius norm is accumulated outward row-by-row in `flint.arb`:
     $$\mathrm{err}_{V,\ell^2} = \left(\sum_{j=0}^N \frac{\mathrm{fl\_sum}_n(V_{\mathrm{rad},j,n}^2) + 2F\cdot 2^{-1074}}{1 - \gamma_{F+2}}\right)^{1/2} \le 2.33673 \times 10^{-11}$$
     (covering any summation tree order and subnormal/underflow in $v^2$ and row sums; verified in 256-bit `arb` across 30 random plus 7 boundary/underflow-stress entries including $(1001,246)$, $(1001,281)$, $(1001,228)$, and $(1001,214)$ with `max_V_spot` $\le 1.95 \times 10^{-16}$, and on 200 additional random entries with max `diff / V_rad` $= 0.151$).
2. **$p_k(u_n)$ (`err_p_entry`) — uniform weighted Hermite-grid certification:** Rather than relying on a float64 three-term recurrence with spot-checking, `compute_certified_p` evaluates the **entire** weighted Hermite table $\psi_k(x_v) w_x(x_v)$ across **all** $(N+1)(K_x+1) = 1002 \times 2561 = 2{,}566{,}122$ grid entries directly in 1024-bit outward-rounded `flint.arb` (with $\pi$ recomputed at 1024 bits), recording the uniform maximum ball radius
   $$r_{\max} = \max_{\substack{0 \le k \le N \\ 0 \le v \le K_x}} \operatorname{rad}\bigl(\psi_k(x_v) w_x(x_v)\bigr) \le 3.78750 \times 10^{-161} \ll 10^{-100}.$$
   Converting each ball `pc` to IEEE-754 binary64 via `float(pc)` (Arb's `arf_get_d(mid, ARF_RND_NEAR)`) rounds `mid(pc)` to the nearest binary64 value, so every single entry $f = \mathrm{psix}[k, v]$ satisfies
   $$|f - \mathrm{mid}(\mathrm{pc})| \le u\,|\mathrm{mid}(\mathrm{pc})| + 2^{-1074} \le \frac{u}{1-u}|f| + 2^{-1074} \le 2u|f| + 2^{-1073},$$
   and hence $|f - \psi_k(x_v) w_x(x_v)| \le 2u|f| + 2^{-1073} + r_{\max}$ uniformly for all $(k, v)$. (This bound is also checked explicitly on every entry of the 8 full rows recomputed in 1536-bit `arb`.) Let $L_1 := (1 - \gamma_{K_x+2})^{-1}\bigl(\max_{0 \le k \le N} \sum_{v=0}^{K_x} |\mathrm{psix}[k, v]| + (K_x+1)2^{-1073}\bigr)$, where $\gamma_m := \frac{mu}{1-mu}$. Summing over $v = 0, \dots, K_x$ gives the uniform $\ell^1$ Hermite conversion bound
   $$E_{\psi, 1} := 2u L_1 + (K_x + 1)(2^{-1073} + r_{\max}).$$
   Since $h_x = 1/128$ and $w_B l x_v = 3 l v / 512$ are exact dyadic rationals in binary64, the float64 evaluation of $B(x_v) = \ell x_v + \sum_{l=1}^6 b_l \sin(w_B l x_v)$ incurs at most $3u|\ell| x_v$ on the linear term, $4u|b_l|$ per harmonic (under $\le 2$ ulp libm `sin`), and $6u$ from the six sequential additions, so $\max_v |\mathrm{Bg}_{\mathrm{fl}}[v] - B(x_v)| \le e_B := 16u(|\ell| A_x + \sum_{l=1}^6 |b_l|)$ (and $B_{\max} := \max_v |\mathrm{Bg}_{\mathrm{fl}}[v]| + e_B$). With `rad_Delta` computed outward in `flint.arb` as $|\mathrm{arb}(\Delta_f) - \Delta|$, the phase $u_n B(x_v)$ error satisfies
   $$\delta_{\mathrm{ph},\max} := (F|\Delta_f|)\,e_B + (F\,\mathrm{rad}_\Delta + u F |\Delta_f|)\,B_{\max} + u (F |\Delta_f|) B_{\max} + 2^{-1073},$$
   and `cos`/`sin` ($\le 2$ ulp) adds at most $2u$. Combining with Higham's dot-product bound $\gamma_{K_x+2}$ over $K_x + 1$ terms (and $2(K_x+1)2^{-1073}$ for any subnormal products/sums) yields the uniform outward-rounded `flint.arb` bound over all $k = 0, \dots, N$ and $n = 1, \dots, F$:
   $$\mathrm{err}_p := \gamma_{K_x+2}(1 + 2u)L_1 + (\delta_{\mathrm{ph},\max} + 2u)L_1 + E_{\psi, 1}(1 + 2u) + 2(K_x+1)2^{-1073} \le 5.0034 \times 10^{-12}.$$
   Discrete Bessel norms verify $\max_{0 \le k \le N} \sum_v \psi_k(x_v)^2 w_v \le 1 + 10^{-6}$ and $\max_{0 \le k \le 50} |\sum_v \psi_k(x_v)^2 w_v - 1| < 10^{-12}$, and independent 1536-bit `flint.arb` direct summation at 8 random/boundary $(k, n)$ pairs (including $(0,1)$ and $(N,F)$) observes max discrepancy $1.555 \times 10^{-15} \ll \mathrm{err}_p$.
3. **Explicit iterative radix-2 Cooley–Tukey FFT bound (`nfft = 2048 > 2(N+1) = 2004`, $L = \log_2 2048 = 11$):** In each butterfly stage $s = 1, \dots, L$, the twiddle angle $\theta = \pm 2\pi j/m \in (-\pi, \pi)$ has rounding error $\le 3u|\theta| < 10u$ (conservatively $\le 51u$), giving $|\mathrm{fl}(w) - w| \le 75u$; complex multiplication adds $\le 3u|b|$; butterfly addition/subtraction adds $\le u|a \pm t|$. Since the exact DFT butterfly scales $\ell^2$ norm by $\sqrt{2}$, the error vector satisfies
   $$\|e_s\|_2 \le \sqrt{2}(1 + 82u)\|e_{s-1}\|_2 + 82 u\sqrt{2}\|a_{s-1}\|_2, \qquad \|a_s\|_2 = 2^{s/2}\|x\|_2.$$
   By induction, $\|\mathrm{FFT}_{\mathrm{fl}}(x) - \mathrm{FFT}(x)\|_2 \le ((1 + 82u)^L - 1)\sqrt{n_{\mathrm{fft}}}\,\|x\|_2 \le 100 L u \sqrt{n_{\mathrm{fft}}}\,\|x\|_2$ (explicitly asserted in `flint.arb`; dividing by $n_{\mathrm{fft}}$ in the inverse FFT yields $100 L u / \sqrt{n_{\mathrm{fft}}}\,\|\hat x\|_2$ plus conservative scaling allowance $u\|y\|_2$).
4. **Parseval-tight propagation for $R = K^4 \bmod z^{N+1}$ (including initial product rounding):** All error recurrences below are evaluated outward-rounded in `flint.arb`. Accounting for float64 rounding in computing `max_pl2` $= \max_u \|p_{\mathrm{mid}}(u)\|_2$ gives
   $$M_{K,0} := \frac{\mathrm{max\_pl2}^2}{(1 - u)^2(1 - \gamma_{N+2})} \ge \max_{i,j} \|p_i\|_2\|p_j\|_2.$$
   For each active pair $(i, j)$, the initial product $K_{\mathrm{pad}}[b] = \mathrm{fl}(p_i[b]\,p_j[b])$ satisfies $\|e_{K,0}\|_2 \le u\|K_{\mathrm{ex}}\|_2 \le u\|K_{\mathrm{ex}}\|_1 \le u M_{K,0}$ and $\|K_{\mathrm{pad}}\|_2 \le (1 + u)M_{K,0} =: M_K$. Propagating through the forward FFT (using $\|\mathrm{DFT}(e_{K,0})\|_2 = \sqrt{n_{\mathrm{fft}}}\|e_{K,0}\|_2$) gives
   $$\|e_{\widehat K}\|_2 \le \gamma_{\mathrm{fft}}\sqrt{n_{\mathrm{fft}}}\,M_K + \sqrt{n_{\mathrm{fft}}}\,e_{K,0}, \qquad \gamma_{\mathrm{fft}} := 100 L u.$$
   Since $\|\widehat K_{\mathrm{ex}}\|_\infty \le M_{K,0}$ and $\|\widehat K_{\mathrm{ex}}\|_2 \le \sqrt{n_{\mathrm{fft}}}\,M_{K,0}$, complex pointwise squaring (error $\le 4u|z|^2$) obeys
   $$\|e_{\widehat K^2}\|_2 \le (2 + 8u)M_{K,0}\|e_{\widehat K}\|_2 + (1 + 4u)\|e_{\widehat K}\|_2^2 + 4u\sqrt{n_{\mathrm{fft}}}\,M_{K,0}^2.$$
   Applying the inverse FFT error bound, taking `.real`, truncating to $[0, N]$ (preserving $\|Q_{\mathrm{ex}}\|_1 \le M_{K,0}^2 =: M_{Q,0}$ and never increasing $\|e_Q\|_2$), and repeating once more for $Q \mapsto R = Q^2$ proves $\|e_R\|_\infty \le \|e_R\|_2 \le 1.1013 \times 10^{-12}$ (spot-checked on 8 pairs against exact `arb_poly`, max discrepancy $4 \times 10^{-18}$).
5. **Pair pruning, chunked matmul, zero-node, and polynomial evaluation errors:** Column norms `V_l2_hi` and `V_r_l2_hi` are bounded outward (including $2(N+1)\cdot 2^{-1074}$ and $(1-\gamma_{N+3})^{-1}$), and no pair is skipped without entering `pruned_bound` (no `V_l2 == 0` shortcut). Pairs with `V_l2_hi[i] * V_l2_hi[j]` $< 10^{-16}$ are pruned with their exact $\ell^1$ contribution bounded outward by `pruned_bound` ($\le 3.8 \times 10^{-14}$). Inside the active loop (`283742` pairs across **`n_chunks = 4752`** explicitly counted chunks of size $m \le 64$): scaling `Vd = V_mid * d2_f` adds $\le u$ per factor ($2u$ in `W_blk`), multiplying by `wt in {1, 2}` is exact, `W_blk = Vd[:, i:i+1] * (Vd[:, cj] * wt)` adds $\le u$, each chunk matmul `W_blk @ R` adds $\le \gamma_{64}$, and the `n_chunks` sequential additions `C_mid += W_blk @ R` add $\le \gamma_{n_{\mathrm{chunks}}}$. By Higham Lemma 3.3, the combined relative factor is bounded by $\gamma_{n_{\mathrm{chunks}} + 68} = \gamma_{4820}$; `pair_V_sum[a]` is inflated by $(1 - \gamma_{n_{\mathrm{chunks}}+66})^{-1}$ (plus $2 n_{\mathrm{active}} 2^{-1073}$); exact `d2_f` vs. $2\Delta$ rounding adds $\varepsilon_{d_2} := |d_{2,f}^2 - 4\Delta^2|/d_{2,f}^2$; and explicit subnormal allowances ($2^{-1050}$ on `e_K0_l2`/`e_R_inf`, $2^{-1020}$ on `e_fft_tot`, $2^{-1040}$ on `e_eval_tot`, $2F\cdot 2^{-1073}$ on `V_l1_sum`, and $(N+1)^2 2^{-1073}$ on `sum_abs_C_hi`) cover every intermediate binary64 underflow. Summing over the exact count $n_b(a) = |\{b \le N - a : a + b \text{ odd}\}|$ for each row $a = 0, \dots, N$ (using $\sum_b |R_{\mathrm{ex}}[b]| \le M_{K,0}^4$) gives $e_{\mathrm{fft}} \le 4.108336 \times 10^{-9}$. Explicit zero-node rounding (with $\gamma_{F+16}$, $|d_{2,f} - 2\Delta|/d_{2,f}$, exact `abs(V0_z[j]).upper()`, and `max_p_entry`) and polynomial evaluation rounding (with $\gamma_{8N+16}$ and `sum_abs_C_hi`) combine into
   $$E_{\mathrm{head}} = E_{\mathrm{analytic}} + \mathrm{pruned\_bound} + e_{\mathrm{fft}} + e_{\mathrm{zero}} + e_{\mathrm{eval}} \le 9.435604 \times 10^{-9}$$
   (with $E_{\mathrm{analytic}} \le 5.321698 \times 10^{-9}$ and $e_{\mathrm{fft}} \le 4.108336 \times 10^{-9}$).

---

## 5. Certified Fourth-Derivative Graph Tail Bound (Step 4)

To bound $\sum_{n > N,\, n\text{ odd}} |c_n(H_{G,m})|$, let $D = z \frac{d}{dz}$. For every $\rho \in [\rho_{\min}, 1)$ with $\rho_{\min} = 1 - 10^{-8}$, $H_{G,m}(z)$ is holomorphic on $|z| < 1$, and by oddness and 4-fold symmetry of $|D^4 H_{G,m}(\rho e^{i\theta})|^2$,
$$
\sum_{\substack{n \ge 1 \\ n\text{ odd}}} n^8 |c_n(H_{G,m})|^2 \rho^{2n}
= \frac{2}{\pi}\int_0^{\pi/2} \bigl|D^4 H_{G,m}(\rho e^{i\theta})\bigr|^2\,d\theta.
$$
By the chain rule for $z(u) = z e^u$,
$$
D^4 \mathcal{H}(a(z), b(z))
= \sum_{1 \le p+s \le 4} \frac{4!}{p!s!}\,\bigl[u^4\bigr]\bigl((a(u)-a(0))^p (b(u)-b(0))^s\bigr)\,\partial_a^p\partial_b^s \mathcal{H}(a_0, b_0),
$$
with $a(z) = P_{G,m}(z)$ and $b(z) = -z$. Each mixed partial $|\partial_a^p \partial_b^s \mathcal{H}(a_0, b_0)|$ (14 pairs $(p, s)$ with $1 \le p+s \le 4$) is bounded by $\frac{\pi}{2}\min\bigl(S_{p,s}(|a_0|),\, D_p(a_0) D_s^{[4]}(b_0)\bigr)$ whenever applicable:

1. **Mixed-energy bounds $S_{p,s}(r)$ (Peng `arXiv:2610.24417v1`, Sec. 5 / App. B):** Define the primary-smoothed function $G_r(w, x) = \mathbb{E}_Z f_G(\sqrt{r}\,w + \sqrt{1-r}\,Z, x) = \operatorname{erf}\!\bigl(\frac{\sqrt{r}\,w + U(S(x))}{\sqrt{2(1-r)}}\bigr)$ and
   $$
   S_{p,s}(r) := \sum_{j,\beta} (j)_p (|\beta|)_s r^{j-p} A_{j,\beta}^2
   = r^{-p}\sum_{|\alpha|=s}\frac{s!}{\alpha!}\,\bigl\|\partial_w^p \partial_x^\alpha G_r\bigr\|_2^2.
   $$
   Programmatic Faà di Bruno differentiation (`build_bell_terms`, covering all 11 canonical partitions of $s \le 4$ with exact multinomial counts summing to $4^s$, self-tested against central finite differences) and exact rational Gaussian expectations of $J_{m_1}(T) J_{m_2}(T)$ under $T \sim \mathcal{N}\bigl(\frac{1-r}{1+r} L, \frac{r(1-r)}{1+r}\bigr)$ express each $S_{p,s}(r)$ as $\frac{2}{\pi\sqrt{1-r^2}}$ times a finite linear combination of factorized integrals $\int_{\mathbb{R}} \widehat g(t) \prod_{i=1}^4 \varphi_i(t)\,dt$. Because both $B(x)$ and $U(s)$ are **odd**, every derivative satisfies $B^{(d)}(-x) = (-1)^{d+1} B^{(d)}(x)$ and $U^{(d)}(-s) = (-1)^{d+1} U^{(d)}(s)$; thus each local weight $\prod (B^{(d)}(x))^e$ has parity $\sum (d+1)e \bmod 2$ and each scalar profile $e^{-U(s)^2/(1+r)} U(s)^h \prod (U^{(d)}(s))^e$ has parity $h + \sum (d+1)e \bmod 2$ (both checked explicitly at nonzero points in `verify.py`).
   We certify all $9 \times 14 = 126$ values $S_{p,s}(r)$ at the 9 radii $r \in \{0.81, 0.83, \dots, 0.97\}$ using $\Delta_0 = \pi/32$ (true Poisson period $2\pi/\Delta_0 = 64$; using the smaller $L_0 = 40$ in the translate bound is verified strictly conservative, $\varepsilon_t(64) < \varepsilon_t(40)$ for all 9 radii and $0 \le h \le 8$), $N_f = 1600$ ($T = 50\pi$), $h_x = 1/256$, $A_x = 10$, $y_x = 1/8$, $h_s = 1/64$, $Z = 12$, $y_s = 2/5$, with complete strip quadrature, spatial tail, frequency cutoff, Poisson translate, recursive cross-term, and float64 rounding allowances. Because each $S_{p,s}(r)$ is a power series in $r$ with nonnegative coefficients, it is increasing and convex on $[0, 1)$, justifying both monotone backward tightening ($S_{p,s}(r_i) \le \min(U_i, U_{i+1})$) and linear secant interpolation between adjacent radii.

   Complete table of all 126 certified outward-rounded upper bounds $S_{p,s}(r)$ (rounded up at 6 decimal places via `fmt_ceil`):

   | $r$ | $S_{0,1}$ | $S_{0,2}$ | $S_{0,3}$ | $S_{0,4}$ | $S_{1,0}$ | $S_{1,1}$ | $S_{1,2}$ | $S_{1,3}$ | $S_{2,0}$ | $S_{2,1}$ | $S_{2,2}$ | $S_{3,0}$ | $S_{3,1}$ | $S_{4,0}$ |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | 0.81 | 0.089213 | 0.671218 | 109.941892 | 57236.932982 | 1.070675 | 0.218656 | 3.841392 | 1012.439047 | 2.528665 | 1.779968 | 46.303221 | 20.957910 | 23.457485 | 276.210731 |
   | 0.83 | 0.093976 | 0.758540 | 133.893302 | 73904.047878 | 1.125846 | 0.259602 | 4.961180 | 1414.036543 | 3.010780 | 2.351676 | 67.396682 | 27.690941 | 34.644788 | 408.076493 |
   | 0.85 | 0.099690 | 0.873292 | 168.158546 | 99447.161805 | 1.192207 | 0.314662 | 6.632275 | 2069.966248 | 3.659152 | 3.217508 | 102.983743 | 37.891230 | 53.724681 | 633.019705 |
   | 0.87 | 0.106708 | 1.030171 | 219.905957 | 141294.366124 | 1.273924 | 0.391725 | 9.269481 | 3220.154788 | 4.566787 | 4.604447 | 167.525290 | 54.235863 | 88.709797 | 1045.565716 |
   | 0.89 | 0.115600 | 1.256111 | 303.860848 | 216232.739291 | 1.377720 | 0.505408 | 13.749457 | 5435.670620 | 5.906054 | 6.996465 | 296.289148 | 82.433844 | 159.285628 | 1877.978509 |
   | 0.91 | 0.127360 | 1.605724 | 454.288058 | 368175.327877 | 1.515309 | 0.685688 | 22.173507 | 10296.168915 | 8.030519 | 11.564088 | 589.334243 | 136.295375 | 321.720599 | 3794.252031 |
   | 0.93 | 0.143920 | 2.206807 | 766.432425 | 738979.239974 | 1.709470 | 1.003529 | 40.567472 | 23222.242053 | 11.777389 | 21.694978 | 1399.259190 | 255.796291 | 775.820659 | 9152.544388 |
   | 0.95 | 0.169714 | 3.432377 | 1589.732983 | 1968412.922797 | 2.012500 | 1.668550 | 91.786234 | 70349.140981 | 19.620251 | 50.360769 | 4474.926114 | 594.035756 | 2520.504309 | 29744.168036 |
   | 0.97 | 0.218366 | 6.902863 | 5063.339030 | 9478751.641365 | 2.585192 | 3.602996 | 320.969203 | 390977.826288 | 42.444601 | 180.780186 | 26339.220738 | 2133.408043 | 15074.329804 | 177945.736758 |

   *(Cross-checked independently via $1.5 \times 10^6$-sample Rao–Blackwellized Monte Carlo for all 14 pairs at $r = 0.81$—every pair within $\pm 1\sigma$ except heavy-tailed $S_{0,4}$, where a $6 \times 10^6$-sample exact-$Z$ Monte Carlo gives $51097.79 \pm 1201.94$ vs. central value $52276.84$ and certified upper bound $57236.93$.)*

2. **Complex Gaussian density bounds $D_p(a) D_s^{[4]}(b)$:** Whenever $|\operatorname{Re}(a_0)| < 1$ and $|\operatorname{Re}(b_0)| < 1$ strictly on a panel, the complex Mehler density majorants $D_j(z)$ and fourfold convolution majorant $D_s^{[4]}(b) = s![t^s]\bigl(\sum_{j=0}^4 \frac{D_j(b)}{j!} t^j\bigr)^4$ (evaluated purely in outward `flint.arb`/`acb`) provide an independent upper bound valid even when $|a_0| \ge 0.97$.

3. **2048-panel cover and Fatou limit:** Partitioning $[0, \pi/2]$ into $N_{\mathrm{circle}} = 2048$ equal intervals $I_k$ and enclosing $z \in [\rho_{\min}, 1]\,e^{i I_k}$ directly in `flint.acb` yields a uniform bound $M_{m,k} \ge \sup_{\rho \in [\rho_{\min}, 1),\, \theta \in I_k} |D^4 H_{G,m}(\rho e^{i\theta})|$. Hence
   $$
   \sum_{\substack{n \ge 1 \\ n\text{ odd}}} n^8 |c_n(H_{G,m})|^2 \rho^{2n}
   \le \frac{1}{N_{\mathrm{circle}}}\sum_{k=0}^{N_{\mathrm{circle}}-1} M_{m,k}^2 =: C_{4,m}^2
   $$
   for every $\rho \in [\rho_{\min}, 1)$. Taking $\rho \to 1^-$ by monotone convergence (Fatou's lemma) gives $\|D^4 H_{G,m}\|_2 \le C_{4,m}$ ($C_{4,1} \le 448269.113242$, $C_{4,2} \le 454168.5921$). By Minkowski's inequality, the weighted graph mixture $H_G^{\mathrm{mix}} = \sum_m w_{G,m} H_{G,m}$ satisfies $\|D^4 H_G^{\mathrm{mix}}\|_2 \le C_4 := \sum_m w_{G,m} C_{4,m} \le 448248.190689$. Finally, by Cauchy–Schwarz and $\sum_{n \ge N+2\text{ odd}} n^{-8} \le \frac{1}{2}\int_N^\infty x^{-8}\,dx = \frac{1}{14 N^7}$ (since $2 n^{-8} \le \int_{n-2}^n x^{-8}\,dx$ for every odd $n \ge N+2$),
   $$
   \mathrm{tail}_G := \sum_{\substack{n \ge N+2 \\ n\text{ odd}}} \bigl|c_n(H_G^{\mathrm{mix}})\bigr| \le \frac{C_4}{\sqrt{14 N^7}} \le 0.000003775159075.
   $$

---

## 6. Final Certified Inequality (Step 5)

Combining Steps 1–4 in outward-rounded `flint.arb` (with $\pi$ independently cross-checked against exact rational Machin bounds `16 atan(1/5) - 4 atan(1/239)` using 40 and 12 terms) and converting outward via exact integer scaling and `Decimal` `ROUND_FLOOR` / `ROUND_CEILING`:

| Quantity | Certified Bound |
|---|---|
| $c_1(\mu)$ | $\ge 0.88265293563334$ |
| $\sum_{3 \le n \le 1001,\, n\text{ odd}} |c_n(\mu)|$ | $\le 0.00000501932268$ |
| $w_G \cdot E_{\mathrm{head}}$ | $\le 0.00000000943157$ |
| $\mathrm{tail}_{\mathrm{lin}}$ | $\le 0.00000055390623$ |
| $\mathrm{tail}_G = \sum w_{G,m} \mathrm{tail}_{G,m}$ | $\le 0.00000377515908$ |
| $\Gamma(\mu)$ | $\ge 0.88264357781380$ |
| $\pi / (2\,\Gamma(\mu))$ | $\le 1.77964964146181$ |

In exact `fractions.Fraction` arithmetic, setting $\Gamma_q = \mathrm{lower}(\Gamma(\mu))$ and $\pi_{\mathrm{hi}} = \mathrm{upper}(\pi)$, we verify
$$
2 \cdot \frac{35593}{20000} \cdot \Gamma_q - \pi_{\mathrm{hi}} \approx 6.329 \times 10^{-7} > 0.
$$
By Proposition 1, this proves
$$
K_G(\mathbb{R}) < \frac{35593}{20000} = 1.77965. \qquad \blacksquare
$$

---

## 7. Honest Caveats and Trust Boundary

1. **Partial result:** Only an upper bound is improved. Combined with the metadata-reported lower-bound record $K_G(\mathbb{R}) \ge 10^{12}/563515105477 > 1.774575322437057$ (`zenodo.25426249`, v3.0), the gap remains $\approx 0.00507$.
2. **Floating-point acceleration with proved error bounds:** All exact rational checks, linear components, the entire weighted Hermite table `psix` (all $1002 \times 2561$ entries at 1024 bits), the $\widetilde V_j$ far-tail bound ($x_{\mathrm{lo}} \ge 50$), active $\phi(x_a)/\phi_{\mathrm{hi}}(x_{\mathrm{lo}})$ initializations (256 bits) and `V_rad` Frobenius norm, analytic head/energy error budgets, FFT/matmul/chunked-addition error propagation bounds, zero-node evaluations, complex Gaussian density bounds, circle aggregation, and the final comparison run directly in `fractions.Fraction` or outward-rounded `flint.arb`/`acb`. Large inner products ($\widetilde V_j$ via periodic `frexp()`-scaled recurrence with `nextafter` outward bounds and $2^{-1074}$ underflow allowances, $p_k$, $\varphi_i$, $\widehat g$) and explicit iterative radix-2 FFTs run in IEEE-754 binary64 with proved outward error allowances added directly into the certified budget.
3. **Environment assumptions and conservative constant:** IEEE-754 round-to-nearest-even binary64 arithmetic (with Arb's `arf_get_d(..., ARF_RND_NEAR)` for `float(pc)`) and standard `math.sin`/`cos`/`exp` accuracy ($\le 2$ ulp) are assumed where the float64 bounds apply (with generous margins: $\le 75 u$ twiddle error, $100 L u \sqrt{n_{\mathrm{fft}}}$ FFT constant, $16\text{--}128 u$ profile margins). In Step 4, `verify.py` keeps the conservative `L_0 = 40` while $\Delta_0 = \pi/32$ has true Poisson period $2\pi/\Delta_0 = 64$; $\varepsilon_t(64) < \varepsilon_t(40)$ is verified explicitly for all 9 radii and all $0 \le h \le 8$.

---

## References

1. A. Grothendieck, *Résumé de la théorie métrique des produits tensoriels topologiques*, Bol. Soc. Mat. São Paulo **8** (1953), 1–79. (Background reference as cited in `arXiv:2610.24417v1`.)
2. J.-L. Krivine, *Constantes de Grothendieck et fonctions de type positif sur les sphères*, Adv. Math. **31** (1979), 16–30. (Background reference as cited in `arXiv:2610.24417v1`.)
3. A. Naor and O. Regev, *Krivine schemes are optimal*, Proc. Amer. Math. Soc. **142** (2014), 4315–4320 (`arXiv:1205.6415`). (Background reference as cited in `arXiv:2610.24417v1`.)
4. S. Heilman, C. Jones, and G. Malavolta, *Primal/Dual Method for the Grothendieck Constant*, `arXiv:2610.10477v2` (2026). (Primary source `main.tex` inspected.)
5. J. Ren, *A real Grothendieck upper bound from a five-variable sign function*, GitHub note and code, commit `af699052` (Sep 13, 2026). (Cited as in `arXiv:2610.24417v1`.)
6. B. Peng, *Certified Fourier rounding for the real Grothendieck inequality*, `arXiv:2610.24417v1` (Oct 17, 2026). (Primary LaTeX sources `main.tex`, `head-errors.tex`, `energy-errors.tex`, `tail.tex`, `parameters.tex`, and `anc/` inspected.)
7. A. Uyar, Zenodo record `zenodo.24852153` (Dec 5, 2026). (Zenodo API metadata description read: reports $1.77321150574 < 10^{14}/56394851756937 \le K_G(\mathbb{R}) < 1.779706143292$ and notes the Ren degree-403 Fourier head ceiling $1.77966027$; PDF not parsed.)
8. K. Henry, *A Certified Upper Bound $K_G^{\mathbb{R}} < 1.7797$ on the Real Grothendieck Constant via Smooth Dual-$k$ Graph Thresholds and Multi-Term Graded Linear Rounding*, `zenodo.25123671` (Dec 12, 2026). (`VERIFIED_CERTIFICATE_M1201.txt`, `champion_mixture.txt`, and `grothendieck_upper_bound.tex` §1 inspected.)
9. J. Correia, Zenodo record `zenodo.25426249` v3.0 (Dec 19, 2026). (Zenodo API metadata description read only: reports lower bound $K_G(\mathbb{R}) \ge 10^{12}/563515105477 > 1.774575322437057$.)
10. F. Johansson, *Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic*, IEEE Trans. Comput. **66** (2017), 1281–1292 (`arXiv:1611.02831`). (Library used via `python-flint`.)
