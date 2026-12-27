# PC-293 — Exact Coordinate-Average Gleason Cutoff Identities and Exhaustive UDC $[30,15]_4$ & $[26,13]_4$ Floor

**Problem:** [PC-293: Beating the five-qubit threshold for T-type magic-state distillation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-293)

## Summary of Results

This submission extends the exact family-floor analysis of PC-293 to the previously open **maximum checker length $n = 29$** ($[30,15]_4 \to [[29,1]]$) and **$n = 25$** ($[26,13]_4 \to [[25,1]]$), complementing [#165](https://github.com/OpenRSI-Foundation/physics-commons/issues/165) (which covered shortened four-circulant $[24,12]_4 \to [23,11]_4$ and the $n = 27$ direct-extension parity lemma):

1. **Exact coordinate-average integer Gleason identities at $q = 3/7$** (`proof.md`, Theorem 1; `verify_all.py`) for Hermitian self-dual $[N, N/2]_4$ codes with $N \in \{6, 12, 18, 24, 26, 28, 30\}$ under canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ ($\sigma = +1$) and **uniform coordinate averaging** $\overline{S}_j = (1 - 2j/N) A_{2j}$, $\overline{X}_j = \frac{2j}{3N} A_{2j}$ (which coincides with every individual shortening coordinate $D_{C,p}$ **when all $N$ coordinates are equivalent**, such as coordinate-transitive or UDC codes, but **not** for individual non-equivalent coordinates of general codes):
   - At **$N = 30$ ($n = 29$)**, the coefficient of $A_8$ vanishes identically in the coordinate average:
     $$30 \cdot 7^{15} \frac{\overline{D}(1/\sqrt{7})}{t} = 35 \cdot 2^{30}\,(2221 A_2 + 90 A_4 + 45 A_6 - A_{10} - 8100 A_0).$$
     This proves $\overline{D}(1/\sqrt{7}) < 0$ (hence $D_{C,p}(1/\sqrt{7}) < 0$ on at least one coordinate, and on every coordinate when all coordinates are equivalent) for every $[30,15,\ge 8]_4$ code, every $[30,15,6]_4$ code with $A_6 < 180$, and every $[30,15,4]_4$ code with $2A_4 + A_6 < 180$. It does **not** exclude individual non-equivalent shortening coordinates of general codes.
   - At **$N = 24$ ($n = 23$)**, both $A_6$ and $A_8$ vanish identically, giving $24 \cdot 7^{12} \overline{D}(1/\sqrt{7})/t = 7 \cdot 2^{23}\,(4246 A_2 + 72 A_4 - A_{10} - 3240 A_0)$ and proving $\overline{D}(1/\sqrt{7}) < 0$ for all $[24,12,\ge 6]_4$ codes (not a single-coordinate exclusion for general non-equivalent codes).
   - At **$N = 18$ ($d_C \ge 6$)**, **$N = 26$ ($d_C \ge 8$, $\sigma = +1$, where $\overline{D}(1/\sqrt{3}) = 0$ fixes $A_8 = 117$)**, and **$N = 28$ ($d_C \ge 8$)**, $\overline{D}(1/\sqrt{7}) < 0$ is proved identically in one line (and for $N = 28 \equiv 4 \pmod 6$, single-coordinate MacWilliams duality also forces $A_{C,p}(1/\sqrt{3}) = B_{C,p}(1/\sqrt{3}) = 0$ at every coordinate $p$).
2. **Explicit counterexample to single-coordinate $2A_4 + A_6 < 180$ exclusion (revision 1)** (`proof.md`, Section 2.1; `verify_all.py`): The earlier claim that no $[30,15,4]_4$ code with $2A_4 + A_6 < 180$ has $D(1/\sqrt{7}) \ge 0$ is **withdrawn**. The direct sum $e_6 \oplus (G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4)$ of the hexacode $[6,3,4]_4$ and the $\mathbb{F}_4$-span of the extended binary Golay code $[24,12,8]_2$ is Hermitian self-dual $[30,15,4]_4$ with $A_2 = 0, A_4 = 45, A_6 = 18$ ($2A_4 + A_6 = 108 < 180$). Shortening on a hexacode coordinate yields $[[5,1,3]] \otimes [[24,0,8]]$ with $D_p(1/\sqrt{7}) = 0$ and exact $q_* = 3/7$, while shortening on a Golay coordinate yields $[[6,0,4]] \otimes [[23,1,7]]$ with $D_p(1/\sqrt{7})/t = -724775731200/678223072849 < 0$; the coordinate average $\frac{6}{30}\cdot 0 + \frac{24}{30} D_6(1/\sqrt{7})/t = -579820584960/678223072849$ matches Theorem 1 identically.
3. **Exhaustive floor of all $91{,}125$ unitary double-circulant (UDC) $[30,15]_4 \to [[29,1]]$ codes** (`proof.md`, Theorem 2 — valid at **every** shortening coordinate $p \in \{0,\dots,29\}$ because all $30$ coordinates are proved equivalent): $166$ canonical orbits ($1$ trivial $d_C = 2$ orbit, $165$ with $d_C \ge 4$); $141$ have $d_C \ge 6$ (max $A_6 = 105 < 180$), $10$ have $d_C = 4$ with $2A_4 + A_6 = 120 < 180$, $13$ remaining $d_C = 4$ orbits are evaluated exactly by block/transfer-matrix DP with Hermitian MacWilliams verification (all giving $90A_4 + 45A_6 - A_{10} - 8100 \le -13824 < 0$), and $1$ orbit (`000010000100002` = $e_6^5$) attains exact $q_* = 3/7$. Zero orbits beat $3/7$.
4. **Exhaustive classification of all $12{,}285$ UDC $[26,13]_4 \to [[25,1]]$ codes** (`proof.md`, Theorem 3 — valid at **every** shortening coordinate $p \in \{0,\dots,25\}$ by coordinate equivalence): $20$ canonical orbits ($1$ trivial $d_C = 2$ orbit, $19$ with $d_C \ge 4$); exact $2^{24}$ weight-enumerator sweep (checking both $\sigma = \pm 1$) finds **$0$ valid thresholded codes** with $q_* < 1$ under canonical $M_3$-preserving signs.
5. **Certified witness (`submission/code.json`)**: the $29$-qubit $e_6^5$ code (`[[5,1,3]] ⊗ [[6,0,4]]^{⊗4}`), which attains equality with the Bravyi–Kitaev record ($q_* = 3/7$, `level: "A"`, `milestone: "L2"`, `improves_record: false`). Unchanged byte-identically in revision 1.

## Checker Verdict

Exact stdout of the unmodified official PC-293 checker on `submission/code.json` (saved in `check_output.txt`, 5.73 s):

```json
{"valid": true, "level": "A", "milestone": "L2", "score": 0.42857142857142855, "objective": 0.42857142857142855, "improves_record": false, "objective_interval": ["3/7", "3/7"], "message": "Certified the threshold of the 29-qubit code with a T twirl."}
```

## Scope and What Remains Open

- **Proved here:** Exact **coordinate-average** cutoff identities in Theorem 1 (and exact single-coordinate validity whenever all $N$ coordinates are equivalent); explicit counterexample $e_6 \oplus (G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4)$ refuting general single-coordinate exclusion for $2A_4 + A_6 < 180$; exhaustive single-coordinate floor $q_* = 3/7$ for all $91{,}125$ UDC $[30,15]_4$ codes ($d_C \ge 4$) and absence of valid $q_* < 1$ codes among all $12{,}285$ UDC $[26,13]_4$ codes ($d_C \ge 4$), under canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ and logical $T$-axis decoding.
- **Not claimed:** `submission/code.json` is factorizable ($[[5,1,3]] \otimes [[6,0,4]]^{\otimes 4}$) and ties—does not improve—the record $3/7$. Theorem 1 does **not** exclude individual non-equivalent shortening coordinates of general $[18,9,\ge 6]_4$, $[24,12,\ge 6]_4$, $[26,13,\ge 8]_4$ ($\sigma = -1$), $[30,15,\ge 8]_4$, $[30,15,6]_4$ ($A_6 < 180$), or $[30,15,4]_4$ ($2A_4 + A_6 < 180$) codes. Non-circulant $[30,15,6]_4$ codes (both with $A_6 \ge 180$ and non-equivalent codes with $A_6 < 180$), bordered/modified four-circulant codes at $N = 26, 28, 30$, non-$\mathbb{F}_4$-linear stabilizer codes, and non-canonical sign vectors remain open. Companion search code (`src/m3_sa30.cpp`, `src/eval_m3_matrix.cpp`) is provided for reproducing further unitary simulated-annealing searches; no uncompleted search runs are claimed here.

## Reproduction

```bash
./verify.sh
./verify.sh --tamper
```

`verify.sh` runs `PYTHONDONTWRITEBYTECODE=1 python3 verify_all.py` (verifying `submission/code.json`, Theorem 1 Gleason identities, the `e_6 (+) (G_24 (x) F_4)` counterexample, all 14 DP weight enumerators with Hermitian MacWilliams checks, and compiling/regenerating `src/gen_udc30.cpp`, `src/udc30_a246.cpp`, and `src/gen_udc26_and_eval.cpp` in a temporary directory) and checks every file digest in `manifest.json`. Use `./verify.sh --write-cert` to regenerate `certificates/pc293_certificate.json`, `./verify.sh --skip-cpp` for pure-Python verification, and `./verify.sh --tamper` to run the 20-case adversarial tamper suite.

## Repository Contents

- `submission/code.json` — $n = 29$ `e_6^5` stabilizer code ($1{,}186$ bytes, SHA-256 `0e262bf37741ee2b9de027ad834e6bf1ce7ad4bbabcce93df7df3c4f565ff8fe`, untouched in revision 1)
- `check_output.txt` — exact stdout of the unmodified official PC-293 checker (SHA-256 `1bf2df16ea5b1e9175fd16cf4f1bbdba00293ed91b0e5aedbb47241a583d12b6`)
- `proof.md` — full proofs of Theorems 1–3 and the Section 2.1 counterexample
- `verify.sh` — top-level verification and `--tamper` entry point
- `verify_all.py` — standalone exact `Fraction`/Sturm, counterexample, MacWilliams, and C++ regeneration verifier
- `verify_tamper.py` — 20-case adversarial tamper test suite
- `certificates/pc293_certificate.json` — deterministic machine-verified exact certificate
- `manifest.json` — SHA-256 digests and byte sizes of tracked repository files
- `src/gen_udc30.cpp`, `src/udc30_a246.cpp`, `src/gen_udc26_and_eval.cpp` — exhaustive C++17 enumerators and exact weight counters
- `src/m3_sa30.cpp`, `src/eval_m3_matrix.cpp` — companion unitary SA / full-WE tools for `[30,15]_4`
- `data/udc30_orbits_d4.txt` ($165$ rows), `data/udc26_orbits_d4.txt` ($19$ rows)
- `log.md` — chronological research and revision log
- `trace/events.jsonl` — redacted session tool trace (timestamps preserved, local paths/identifiers stripped)
- `LICENSE` — Apache-2.0 for code, CC BY 4.0 for text and data
