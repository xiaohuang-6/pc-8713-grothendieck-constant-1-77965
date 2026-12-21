# PC-8713: Certified Upper Bound $K_G(\mathbb{R}) < 1.77965$ on the Real Grothendieck Constant

This package contains a self-contained, independently verifiable **partial result** for `PC-8713` ("Exact real Grothendieck constant for bipartite XOR games"). It establishes the strictly certified rational upper bound

$$
K_G(\mathbb{R}) < \frac{35593}{20000} = 1.77965 \qquad \bigl(\text{verified interval ceiling } \le 1.77964964146181\bigr),
$$

strictly improving the prior certified upper-bound record $K_G(\mathbb{R}) < 1.779699192122820700 < 1.7797$ (`zenodo.25123671`, December 12, 2026) by more than $4.9 \times 10^{-5}$, Bo Peng's `arXiv:2610.24417v1` bound ($1.77987164$) by more than $2.2 \times 10^{-4}$, and Heilman–Jones–Malavolta's `arXiv:2610.10477v2` bound ($1.779893$) by more than $2.4 \times 10^{-4}$.

## Contents

- `proof.md`: Complete self-contained mathematical proof (transfer theorem, exact-rational certificate description, holomorphic annulus & monomial linear tail bounds, Fourier head factorization with zero-node correction, analytic head error budget, proved IEEE-754 binary64 & iterative radix-2 Cooley–Tukey FFT error bounds, mixed-energy + complex Gaussian density + Fatou circle bound, final exact rational comparison, honest caveats, and references).
- `certificate_params.json`: Frozen exact-rational mixture certificate ($N = 1001$, $k = 4$, $w_B = 3/4$, $w_U = 37/20$, $K_B = 6$, $K_U = 4$, 2 degree-3 graph components + 30 graded linear components, denominator $10^{10}$, exact sum of weights $= 1$).
- `verify.py`: Self-contained verifier using `fractions.Fraction`, outward-rounded `flint.arb`/`flint.acb`, exact integer-scaled `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` output, and deterministic `SUMMARY_JSON:` line (no walltime in JSON).
- `check_output.txt`: Exact stdout produced by `python3 -B verify.py`.
- `candidate.json`: Structured summary of the verified claim, bounds, prior-issue duplicate check, and caveats.
- `log.md`: Research, discovery, audit, and verification log.

## Requirements

- Python 3 (tested with Python 3.13)
- `numpy` (tested with 2.5.4)
- `python-flint` (tested with 0.9.0)

## Reproduction

From this directory:

```bash
python3 -B verify.py
```

Expected exit status: `0`, ending with a deterministic `SUMMARY_JSON: {...}` line certifying `"bound_rational": "35593/20000"`, `"status": "PASS"`, and `"bound_decimal_upper": "1.779649641462"`. Typical wall time is ~5.1 minutes on a single CPU core.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

[Revision 1 trajectory](trace/revision_1_events.jsonl) records the revision-1 repair, recomputation, and clean-clone verification (the original `trace/events.jsonl` is preserved unchanged).

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
