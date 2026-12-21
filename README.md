# PC-8146: Certified Two-Sided Bounds on the Cubic-Lattice Dimer Constant $\ell_3$

**Result type:** Partial result (does **not** decide the uniform polynomial-time computability or hardness of exact free-boundary box counts $Z(L,M,N)$).

## Main Theorem

The close-packed dimer entropy per site (dimer constant) $\ell_3$ of the simple cubic lattice $\mathbb{Z}^3$ satisfies the rigorously certified two-sided bound

$$0.4456302465 \le \ell_3 \le 0.4517860883.$$

| Bound | Prior Published Best (Oct 2026) | This Work | Improvement |
|---|---|---|---|
| Lower | `0.444775842629...` (Y. Lavi, 6 Oct 2026) | **`0.4456302465`** | **`> +0.000854`** |
| Upper | `0.452010` (Huang et al., Épi, `arXiv:2610.24944v1`, App. A.4, 18 Oct 2026) | **`0.4517860883`** | **`-0.0002239117`** |
| Gap | `~0.0072341574` | **`0.0061558418` (`<= 0.0061558419`)** | **`≈ 14.91%` narrower** (`>= 14.90%`) |

With the tighter concurrent Quantavane comparator (12 Dec 2026, [dimer-constant-z3-0-4520096](https://quantavane.com/results/new/dimer-constant-z3-0-4520096/), $\ell_3 \le \ln(86802398578601/2^{30})/25 = 0.45200959815234875\ldots \le 0.4520096$), the upper-bound gain is `0.0002235117` vs `0.4520096` (`0.0002235099` vs exact, i.e., `≈ 0.00022351`) and the bracket narrowing is `≈ 14.90%` (`14.901185%` vs `0.4520096`, `14.901163%` vs exact). Using Épi's unrounded approximate value `0.452009597554483` gives `≈ 0.0002235093` upper gain and `≈ 14.90%` narrowing (`14.901156%`).

Prior lower benchmarks: Minc (1983) / Schrijver (1998) $B_0 = \frac{1}{2}\log\frac{3125}{1296} = 0.440075842629\ldots$; Csikvári (2016) $0.441075842629\ldots$; Lavi (6 Oct 2026) $0.444775842629\ldots$. Prior upper benchmarks: Ciucu (1998) / Lundow (2001) $0.457547$; Q. He (`arXiv:2607.28810v2`, 11 Aug 2026) $0.452130$ (historical gain `0.0003439117`, `16.29%` narrowing vs `[Lavi, He]`); Huang et al., Épi (`arXiv:2610.24944v1`, Appendix A.4, 18 Oct 2026) $0.452010$ (unrounded $\approx 0.452009597554483$); concurrent Quantavane (12 Dec 2026) $0.4520096$. Non-rigorous estimates place $\ell_3 \approx 0.446\text{–}0.4499$ (Nagle 1966, Vanderstraeten et al. 2018, Otsuka–Akutsu 2022).

## Summary of Contributions

1. **General diagonal sublattice upper-bound framework (Theorems 1–2):** Extends He's rectangular diagonal transfer-matrix bound to *every* finite-index sublattice $L \subset \mathbb{Z}^2$ avoiding $D - D$, with Property C symmetry compression under $G_L = (\mathbb{Z}^2/L)\rtimes K_L$, even-$N$ midpoint reduction, and single-pass exact-integer Collatz–Wielandt certification. The hexagonal Eisenstein lattice $L = \langle(9,0),(3,3)\rangle$ ($N=27$, $K_L \cong S_3$, $|G_L|=162$) attains $L_1$ girth $12$ — matching $(6,6)$ ($N=36$) — with $338\times$ fewer orbits ($124{,}434$ vs $\approx 4.20\times 10^7$).
2. **All-sector certified upper bounds (Theorem 3):**
   - $(5,0,5)$ ($N=25$, $13/13$ sectors): $\ell_3 \le 0.4520095976$ (unrounded `0.452009597555070...`, reproducing the earlier reported numerical precision of Huang et al., Épi, `arXiv:2610.24944v1`, Appendix A.4: `~0.452009597554483`, published bound `0.452010`; consistent with the concurrent 12 Dec 2026 Quantavane result `0.4520096`).
   - $(9,3,3)$ ($N=27$, $14/14$ sectors): $\ell_3 \le 0.4517860883$ (improves Épi's published `0.452010` by `0.0002239117`, concurrent Quantavane's `0.4520096` by `≈ 0.00022351`, and He's `0.452130` by `0.0003439117`).
   - Single-sector midpoint comparisons (not all-sector bounds): $(4,0,4)$ $0.4546724564$ (reproduces He Table 1's $0.454673$), $(19,7,1)$ $0.4529936914$, $(21,4,1)$ $0.4525956053$, $(14,4,2)$ $0.4519649916$.
3. **Analytic multi-cycle lower bound (Theorem 4):** Retains $4$ four-cycles, $36$ six-cycles ($12$ straight planar + $24$ bent 3D), and $128$ eight-cycles ($16$ cube + $16$ planar $3\times 1$ + $32$ staggered + $64$ straight) in the Heilmann–Lieb / Csikvári path identity on $F_L$ (even $L \ge 8$), bounded via coordinate bond-cut reflection positivity and an exact neighbor-partition identity. Certified via exact Hölder/convex minimization and 256-bit `flint.arb` interval enclosure: $\ell_3 \ge 0.4456302465$.

## Files

- `proof.md`: Complete self-contained proofs of Theorems 1–4, full sector tables, certificate SHA-256s, and verified references.
- `verify_lower.py`: Exhaustive 4/6/8-cycle reflection verifier + 256-bit `flint.arb` lower-bound integrator.
- `verify_cert.cpp`: Independent C++17 exact `__uint128_t` Collatz–Wielandt verifier (checks simplicity, Property C automorphisms, exact $\binom{N}{i}$ orbit partition, overflow safety, and strict EOF/positivity).
- `solver_fast.cpp`: Certificate generator (matrix-free double power iteration + `__uint128_t` quantization/check).
- `certs_gz/`: 31 gzipped `DC3L` exact-integer certificates (~8.7 MB total): `lat25_s0..12.bin.gz`, `lat27_s0..13.bin.gz`, `cmp16_s8.bin.gz`, `cmp19_s9.bin.gz`, `cmp21_s10.bin.gz`, `lat28_s14.bin.gz`.
- `verify.py`, `verify.sh`: End-to-end verification script (including 6 negative tamper tests).
- `check_output.txt`: Exact output of `sh verify.sh` (`status: PASS`, exit `0`).
- `candidate.json`, `log.md`: Structured metadata and concise research log.

## Reproduction

Requires `g++` (C++17 with OpenMP), Python 3 with `python-flint` (`flint.arb`) and `numpy`.

```sh
OMP_NUM_THREADS=8 PYTHON_BIN=python3 sh verify.sh
```

Runtime is ~35 s for Part I (`verify_lower.py`) and ~13 min on 8 CPU threads for Part II + III (dominated by exact `__uint128_t` passes on `lat27_s13` and `lat28_s14`; faster with more OpenMP threads). Optional environment overrides: `OMP_NUM_THREADS`, `PYTHON_BIN`, `CXX`, `PC8146_CERT_DIR`.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification for the initial submission (preserved unchanged). [Revision-1 repair trajectory](trace/revision_1_events.jsonl) logs the revision-1 literature comparison updates and fresh verification run. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
