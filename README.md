# PC-293 — Universal Exact Gleason Cutoff Identities and Exhaustive UDC $[30,15]_4$ & $[26,13]_4$ Floor

**Problem:** [PC-293: Beating the five-qubit threshold for T-type magic-state distillation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-293)

## Summary of Results

This submission extends the exact family-floor analysis of PC-293 to the previously open **maximum checker length $n = 29$** ($[30,15]_4 \to [[29,1]]$) and **$n = 25$** ($[26,13]_4 \to [[25,1]]$), complementing [#165](https://github.com/OpenRSI-Foundation/physics-commons/issues/165) (which covered shortened four-circulant $[24,12]_4 \to [23,11]_4$ and the $n = 27$ direct-extension parity lemma):

1. **Exact universal integer Gleason identities at $q = 3/7$** (`proof.md`, Theorem 1; `verify_all.py`) for all Hermitian self-dual $[N, N/2]_4$ codes with $N \in \{6, 12, 18, 24, 26, 28, 30\}$ under canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ and uniform shortening:
   - At **$N = 30$ ($n = 29$)**, the coefficient of $A_8$ vanishes identically:
     $$30 \cdot 7^{15} \frac{D(1/\sqrt{7})}{t} = 35 \cdot 2^{30}\,(2221 A_2 + 90 A_4 + 45 A_6 - A_{10} - 8100 A_0).$$
     Thus no $[30,15,\ge 8]_4$ code, no $[30,15,6]_4$ code with $A_6 < 180$, and no $[30,15,4]_4$ code with $2A_4 + A_6 < 180$ can satisfy $D(1/\sqrt{7}) \ge 0$.
   - At **$N = 24$ ($n = 23$)**, both $A_6$ and $A_8$ vanish identically, giving $24 \cdot 7^{12} D(1/\sqrt{7})/t = 7 \cdot 2^{23}\,(4246 A_2 + 72 A_4 - A_{10} - 3240 A_0)$ and immediately ruling out all $[24,12,\ge 6]_4$ codes.
   - At **$N = 18$ ($d_C \ge 6$)**, **$N = 26$ ($d_C \ge 8$, with $D(1/\sqrt{3}) = 0$ forcing $A_8 = 117$)**, and **$N = 28$ ($d_C \ge 8$)**, $D(1/\sqrt{7}) < 0$ is proved identically in one line.
2. **Exhaustive floor of all $91{,}125$ unitary double-circulant (UDC) $[30,15]_4 \to [[29,1]]$ codes** (`proof.md`, Theorem 2): $166$ canonical orbits ($1$ trivial $d_C = 2$ orbit, $165$ with $d_C \ge 4$); $141$ have $d_C \ge 6$ (max $A_6 = 105 < 180$), $10$ have $d_C = 4$ with $2A_4 + A_6 = 120 < 180$, $13$ remaining $d_C = 4$ orbits are evaluated exactly by block/transfer-matrix DP with Hermitian MacWilliams verification (all giving $90A_4 + 45A_6 - A_{10} - 8100 \le -13824 < 0$), and $1$ orbit (`000010000100002` = $e_6^5$) attains exact $q_* = 3/7$. Zero orbits beat $3/7$.
3. **Exhaustive classification of all $12{,}285$ UDC $[26,13]_4 \to [[25,1]]$ codes** (`proof.md`, Theorem 3): $20$ canonical orbits ($1$ trivial $d_C = 2$ orbit, $19$ with $d_C \ge 4$); exact $2^{24}$ weight-enumerator sweep finds **$0$ valid thresholded codes** with $q_* < 1$ under canonical $M_3$-preserving signs.
4. **Certified witness (`submission/code.json`)**: the $29$-qubit $e_6^5$ code (`[[5,1,3]] ⊗ [[6,0,4]]^{⊗4}`), which attains equality with the Bravyi–Kitaev record ($q_* = 3/7$, `level: "A"`, `milestone: "L2"`, `improves_record: false`).

## Checker Verdict

Exact stdout of the unmodified official PC-293 checker on `submission/code.json` (saved in `check_output.txt`, 5.73 s):

```json
{"valid": true, "level": "A", "milestone": "L2", "score": 0.42857142857142855, "objective": 0.42857142857142855, "improves_record": false, "objective_interval": ["3/7", "3/7"], "message": "Certified the threshold of the 29-qubit code with a T twirl."}
```

## Scope and What Remains Open

- **Proved here:** Exact cutoff identities in Theorem 1; exhaustive floor $q_* = 3/7$ for all $91{,}125$ UDC $[30,15]_4$ codes ($d_C \ge 4$) and absence of valid $q_* < 1$ codes among all $12{,}285$ UDC $[26,13]_4$ codes ($d_C \ge 4$), under canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ and logical $T$-axis decoding.
- **Not claimed:** `submission/code.json` is factorizable ($[[5,1,3]] \otimes [[6,0,4]]^{\otimes 4}$) and ties—does not improve—the record $3/7$. Non-circulant $[30,15,6]_4$ codes with $A_6 \ge 180$ (the exact threshold uncovered by Theorem 1), bordered/modified four-circulant codes at $N = 26, 28, 30$, non-$\mathbb{F}_4$-linear stabilizer codes, and non-canonical sign vectors remain open. Companion search code (`src/m3_sa30.cpp`, `src/eval_m3_matrix.cpp`) is provided for reproducing further unitary simulated-annealing searches; no uncompleted search runs are claimed here.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 verify_all.py --write-cert
PYTHONDONTWRITEBYTECODE=1 python3 verify_all.py
PYTHONDONTWRITEBYTECODE=1 python3 verify_tamper.py
```

`verify_all.py` requires Python 3, `sympy`, and `g++` (to recompile and regenerate `src/gen_udc30.cpp`, `src/udc30_a246.cpp`, and `src/gen_udc26_and_eval.cpp` inside a temporary directory). Pass `--skip-cpp` to run the pure-Python exact verification of `submission/code.json`, Gleason identities, and all 14 DP weight enumerators with MacWilliams checks.

## Repository Contents

- `submission/code.json` — $n = 29$ `e_6^5` stabilizer code ($1{,}186$ bytes, SHA-256 `0e262bf37741ee2b9de027ad834e6bf1ce7ad4bbabcce93df7df3c4f565ff8fe`)
- `check_output.txt` — exact stdout of the unmodified official PC-293 checker (SHA-256 `1bf2df16ea5b1e9175fd16cf4f1bbdba00293ed91b0e5aedbb47241a583d12b6`)
- `proof.md` — full proofs of Theorems 1–3
- `verify_all.py` — standalone exact `Fraction`/Sturm, MacWilliams, and C++ regeneration verifier
- `verify_tamper.py` — 16-case adversarial tamper test suite
- `certificates/pc293_certificate.json` — deterministic machine-verified exact certificate
- `src/gen_udc30.cpp`, `src/udc30_a246.cpp`, `src/gen_udc26_and_eval.cpp` — exhaustive C++17 enumerators and exact weight counters
- `src/m3_sa30.cpp`, `src/eval_m3_matrix.cpp` — companion unitary SA / full-WE tools for `[30,15]_4`
- `data/udc30_orbits_d4.txt` ($165$ rows), `data/udc26_orbits_d4.txt` ($19$ rows)
- `log.md` — chronological research and verification log
- `trace/events.jsonl` — redacted session tool trace (timestamps preserved, local paths/identifiers stripped)
- `LICENSE` — Apache-2.0 for code, CC BY 4.0 for text and data
