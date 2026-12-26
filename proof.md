# Exact Gleason Cutoff Identities and Exhaustive Classification of Unitary Double-Circulant $[30,15]_4$ and $[26,13]_4$ Codes for PC-293

## 1. Setup and Scope

Let $C \subset \mathbb{F}_4^N$ be a Hermitian self-dual $[N, N/2]_4$ code ($N$ even) with Hamming weight enumerator
$$W_C(x, y) = \sum_{j=0}^{N/2} A_{2j}\, x^{N-2j} y^{2j}, \qquad A_0 = 1,\quad A_{2j} \in \mathbb{Z}_{\ge 0}.$$
Shortening $C$ at a coordinate $p$ with canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ yields an $[[n, 1]]$ stabilizer code ($n = N - 1$) with stabilizer weight sum $A(t) = \sum_j (-1)^j S_j t^{2j}$ and logical-coset sum $B(t) = 3 \sigma \sum_{j \ge 1} (-1)^j X_j t^{2j-1}$ ($\sigma \in \{+1, -1\}$ fixed by the logical frame). For uniform coordinate averaging (and *exactly* at every coordinate $p$ whenever $C$ is coordinate-equivalent, as proved below for every unitary double-circulant code),
$$S_j = \left(1 - \frac{2j}{N}\right) A_{2j}, \qquad X_j = \frac{2j}{3N} A_{2j}.$$
At the five-qubit Bravyi–Kitaev benchmark $q_{\mathrm{BK}} = 3/7$ ($t^2 = 1/7$), the distillation difference $D(t) = B(t) - 3t A(t)$ satisfies
$$N \cdot 7^{N/2} \frac{D(1/\sqrt{7})}{t} = \sum_{j=0}^{N/2} (-1)^j (20j - 3N)\, 7^{N/2 - j}\, A_{2j}$$
(for $\sigma = +1$; the physical case requires $A(1/\sqrt{3}) > 0$, $D(1/\sqrt{3}) = 0$, $D > 0$ immediately below $1/\sqrt{3}$, and no root of $D$ in $(1/\sqrt{7}, 1/\sqrt{3})$).

By Gleason's theorem for Hermitian self-dual $\mathbb{F}_4$-linear codes, $W_C(1, \sqrt{u})$ lies in the $\mathbb{Q}$-span of
$$P_1(u)^{N/2 - 3k} P_2(u)^k, \qquad 0 \le k \le \lfloor N/6 \rfloor,$$
where $P_1(u) = 1 + 3u$ and $P_2(u) = u(1 - u)^2$ ($u = y^2$).

---

## 2. Theorem 1 — Exact Universal Integer Identities at $q = 3/7$

Expanding $N \cdot 7^{N/2} D(1/\sqrt{7})/t$ in the Gleason basis and eliminating the basis coefficients in terms of the low-weight counts $A_{2j}$ yields the following exact integer identities (machine-verified on every Gleason basis polynomial in `verify_all.py`):

| $N$ | $n = N-1$ | Automatic $D(1/\sqrt{3})=0$? | Exact Identity for $N \cdot 7^{N/2} D(1/\sqrt{7})/t$ |
| ---: | ---: | :---: | :--- |
| 6 | 5 | Yes | $7 \cdot 2^{6}\,(-A_2)$ |
| 12 | 11 | Yes | $7 \cdot 2^{13}\,(A_4 - 3 A_2 - 90 A_0)$ |
| 18 | 17 | Yes | $7 \cdot 2^{18}\,(189 A_2 + 8 A_4 - 3 A_6 - 918 A_0)$ |
| 24 | 23 | Yes | $7 \cdot 2^{23}\,(4246 A_2 + 72 A_4 - A_{10} - 3240 A_0)$ |
| 26 | 25 | No | $7 \cdot 2^{26}\,(1599 A_2 - 181 A_4 + 3 A_6 + A_8 - 16419 A_0)$ |
| 28 | 27 | Yes | $7 \cdot 2^{29}\,(1683 A_2 - 149 A_4 + 15 A_6 - A_8 - 15015 A_0)$ |
| 30 | 29 | Yes | $35 \cdot 2^{30}\,(2221 A_2 + 90 A_4 + 45 A_6 - A_{10} - 8100 A_0)$ |

For $N = 26$, the pure-$T$ fixed-point condition $D(1/\sqrt{3}) = 0$ imposes the exact linear relation
$$A_8 = 117 A_0 + 132 A_2 + 9 A_4 + 6 A_6,$$
which reduces the $N = 26$ cutoff expression to
$$26 \cdot 7^{13} \frac{D(1/\sqrt{7})}{t} = 7 \cdot 2^{26}\,(1731 A_2 - 172 A_4 + 9 A_6 - 16302 A_0).$$

### Immediate Corollaries (Zero Floating Point)

1. **$N = 18$ ($n = 17$), $d_C \ge 6$:** Setting $A_2 = A_4 = 0$ gives $-3 A_6 - 918 A_0 < 0$. No Hermitian self-dual $[18,9,\ge 6]_4$ code has $D(1/\sqrt{7}) \ge 0$ under uniform shortening.
2. **$N = 24$ ($n = 23$), $d_C \ge 6$:** Both $A_6$ and $A_8$ vanish identically in the identity above. Setting $A_2 = A_4 = 0$ gives $-A_{10} - 3240 A_0 < 0$. (Tight at $e_6^4$: $A_4 = 180, A_{10} = 9720 \implies 72\cdot 180 - 9720 - 3240 = 0$.)
3. **$N = 26$ ($n = 25$), $d_C \ge 8$:** Setting $A_2 = A_4 = A_6 = 0$ with $D(1/\sqrt{3}) = 0$ uniquely forces $A_8 = 117$ and yields $-16302 < 0$. For $d_C = 6$, $D(1/\sqrt{7}) \ge 0$ requires $A_6 \ge 1812$.
4. **$N = 28$ ($n = 27$), $d_C \ge 8$:** Setting $A_2 = A_4 = A_6 = 0$ gives $-A_8 - 15015 A_0 < 0$. For $d_C = 6$, $D(1/\sqrt{7}) \ge 0$ requires $A_6 \ge 1001$.
5. **$N = 30$ ($n = 29$), $d_C \ge 8$ and $d_C = 6$:** The coefficient of $A_8$ vanishes identically!
   - If $d_C \ge 8$ ($A_2 = A_4 = A_6 = 0$), then $30 \cdot 7^{15} D(1/\sqrt{7})/t = 35 \cdot 2^{30}\,(-A_{10} - 8100 A_0) < 0$. This rules out every $[30,15,\ge 8]_4$ code including the extremal extended quadratic-residue code $[30,15,12]_4$ (matching Zurel, Jana, and de Silva, arXiv:2603.18560, Table 2: $p_* \approx 0.24190$, $q_* \approx 0.57471$).
   - If $d_C = 6$ ($A_2 = A_4 = 0$), then $D(1/\sqrt{7}) \ge 0 \iff 45 A_6 - A_{10} \ge 8100$, so **$A_6 \ge 180$** is necessary regardless of $A_8, A_{10}, \dots \ge 0$.
   - If $d_C = 4$ ($A_2 = 0$), then $D(1/\sqrt{7}) \ge 0 \iff 90 A_4 + 45 A_6 - A_{10} \ge 8100$, so **$2 A_4 + A_6 \ge 180$** is necessary regardless of $A_8, A_{10}, \dots \ge 0$.

---

## 3. Theorem 2 — Exhaustive Floor of Unitary Double-Circulant $[30,15]_4 \to [[29,1]]$

Consider all Hermitian self-dual unitary double-circulant (UDC) codes $C(a) = [I_{15} \mid A]$ over $\mathbb{F}_4$, where $A$ is a $15 \times 15$ circulant with first row $a \in \mathbb{F}_4^{15}$ satisfying $A A^\dagger = I_{15}$ (equivalently $a(x)\,a(x^{-1})^2 \equiv 1 \pmod{x^{15}-1}$).

### 3.1 Exact Enumeration

Because $4^2 - 1 = 15$, all $15$th roots of unity lie in $\mathbb{F}_{16}$, so $\mathbb{F}_4[x]/(x^{15}-1) \cong \mathbb{F}_4^3 \times \mathbb{F}_{16}^6$ via the Mattson–Solomon/DFT isomorphism:
- At the $3$ fixed frequencies $j \in \{0, 5, 10\}$ ($\hat{a}_j \in \mathbb{F}_4$), unitarity gives $\hat{a}_j^3 = 1$: $3^3 = 27$ choices.
- The $6$ quadratic orbits $\{1,4\}, \{2,8\}, \{3,12\}, \{6,9\}, \{7,13\}, \{11,14\}$ pair under $j \mapsto 13j \pmod{15}$ as $\{3,12\} \leftrightarrow \{6,9\}$, $\{1,4\} \leftrightarrow \{7,13\}$, and $\{2,8\} \leftrightarrow \{11,14\}$. Each pair satisfies $\hat{a}_{j_0} \hat{a}_{13 j_0}^8 = 1$, uniquely fixing $\hat{a}_{13 j_0} = \hat{a}_{j_0}^{13}$ for every $\hat{a}_{j_0} \in \mathbb{F}_{16}^*$: $15^3 = 3{,}375$ choices.

Thus there are **exactly $27 \times 3{,}375 = 91{,}125$** UDC $[30,15]_4$ codes (`src/gen_udc30.cpp` verifies unitarity on all $91{,}125$).

### 3.2 Coordinate Equivalence and Symmetry Quotient

1. **All 30 shortening coordinates are equivalent:** Cyclic shifts act transitively on $\{0,\dots,14\}$ and on $\{15,\dots,29\}$. Swapping the two blocks maps $[I_{15} \mid A] \mapsto [A \mid I_{15}] = [I_{15} \mid A^\dagger]$. Because $A$ is circulant, coordinate reversal $k \mapsto -k \pmod{15}$ (fixing coordinate $0$) maps $A$ to $A^T$, and Frobenius conjugation $c \mapsto c^2$ (preserving Hamming weights and $M_3$ symmetry) maps $A^T$ to $(A^T)^* = A^\dagger$. Hence shortening $C(a)$ at *any* coordinate $p \in \{0,\dots,29\}$ produces the exact same $(S_j, X_j)$ polynomials as shortening at $p = 0$, matching the uniform coordinate average $S_j = (1 - 2j/30) A_{2j}$, $X_j = (2j/90) A_{2j}$.
2. **Quotient group:** Quotienting by $\mathbb{F}_4^*$ scaling ($3$), cyclic shifts ($15$), multipliers $u \in (\mathbb{Z}/15\mathbb{Z})^*$ ($8$), Frobenius conjugation ($2$), and adjoint $A \mapsto A^\dagger$ ($2$) reduces all $91{,}125$ codes to **exactly $166$ canonical orbits**:
   - $1$ trivial orbit with $d_C = 2$ ($a = \texttt{100000000000000}$: $15$ disjoint Bell pairs, shortening to $[[1,1]]$ plus $14$ ancilla pairs, identity map $f(t)=t$).
   - **$165$ canonical orbits without weight-$2$ words ($d_C \ge 4$)** (`data/udc30_orbits_d4.txt`).

### 3.3 Exact Exhaustive Classification of All 165 Orbits ($d_C \ge 4$)

Every codeword $(u, uA)$ of weight $\le 6$ satisfies $\min(\mathrm{wt}(u), \mathrm{wt}(uA)) \le 3$. Using `src/udc30_a246.cpp`, we enumerate all $4{,}425$ projective vectors of weight $\le 3$ on each side to obtain exact $(A_2, A_4, A_6)$ for all $165$ orbits:

- **$141$ orbits have $d_C \ge 6$** ($A_2 = A_4 = 0$), including $45$ with $d_C \ge 8$ ($A_6 = 0$). The maximum $A_6$ among all $141$ is $105 < 180$. By Theorem 1 (Corollary 5), all $141$ satisfy $D(1/\sqrt{7}) < 0$ strictly.
- **$10$ orbits have $d_C = 4$ with $A_4 = 45, A_6 = 30$**, so $2 A_4 + A_6 = 120 < 180$. By Theorem 1 (Corollary 5), all $10$ satisfy $D(1/\sqrt{7}) < 0$ strictly.
- **$14$ remaining orbits satisfy $2 A_4 + A_6 \ge 180$**. Every single one has either $3$-periodic or $5$-periodic block structure (or is monomial-equivalent to $J_{15} + \omega I_{15}$), so its exact weight enumerator $A_0, A_2, \dots, A_{30}$ is computed from scratch by exact transfer-matrix / block dynamic programming in `verify_all.py` and checked for exact Hermitian MacWilliams invariance $W_C(x, y) = 2^{-15} W_C(x+3y, x-y)$ on all $16$ even degrees:

| Canonical representative $a$ | Structure | $A_4$ | $A_6$ | $A_{10}$ | $90A_4+45A_6-A_{10}-8100$ | Status |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `000010000100002` | $e_6^5$ | 225 | 90 | 16200 | $0$ | Exact $q_* = 3/7$ (`L2`) |
| `000010001100011` | mod-5 DP | 45 | 270 | 24129 | $-16029$ | $D(1/\sqrt{7}) < 0$ |
| `000010001200023` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D(1/\sqrt{7}) < 0$ |
| `000010002100021` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D(1/\sqrt{7}) < 0$ |
| `000010002300012` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D(1/\sqrt{7}) < 0$ |
| `001001001001002` | $e_{10}^3$ (mod-3 DP) | 90 | 900 | 54324 | $-13824$ | $D(1/\sqrt{7}) < 0$ |
| `001011011011011` | mod-3 DP | 90 | 555 | 47034 | $-22059$ | $D(1/\sqrt{7}) < 0$ |
| `001021021021021` | mod-3 DP | 90 | 555 | 47034 | $-22059$ | $D(1/\sqrt{7}) < 0$ |
| `011011011011211` | mod-3 DP | 90 | 555 | 44730 | $-19755$ | $D(1/\sqrt{7}) < 0$ |
| `012012012012112` | mod-3 DP | 90 | 555 | 44730 | $-19755$ | $D(1/\sqrt{7}) < 0$ |
| `111111111111112` | $J_{15}+\omega I_{15}$ | 315 | 2730 | 180180 | $-37080$ | $D(1/\sqrt{7}) < 0$ |
| `112112112112113` | mod-3 DP | 90 | 180 | 28980 | $-20880$ | $D(1/\sqrt{7}) < 0$ |
| `112112112112122` | mod-3 DP | 90 | 180 | 28980 | $-20880$ | $D(1/\sqrt{7}) < 0$ |
| `112132132132132` | $\cong J_{15}+\omega I_{15}$ | 315 | 2730 | 180180 | $-37080$ | $D(1/\sqrt{7}) < 0$ |

Hence **no** UDC $[30,15]_4$ code without weight-$2$ words beats $q_* = 3/7$ under canonical $M_3$-preserving signs and uniform/coordinate-$p$ shortening ($0$ beating $3/7$, $1$ attaining $3/7$: $e_6^5$).

---

## 4. Theorem 3 — Exhaustive Classification of Unitary Double-Circulant $[26,13]_4 \to [[25,1]]$

Over $\mathbb{F}_4[x]/(x^{13}-1) \cong \mathbb{F}_4 \times \mathbb{F}_{4^6} \times \mathbb{F}_{4^6}$, the $2$-adic Frobenius $2^6 \equiv -1 \pmod{13}$ is even, so Hermitian conjugation swaps the two degree-$6$ cyclotomic cosets $\{1,4,3,12,9,10\} \leftrightarrow \{2,8,6,11,5,7\}$. Thus unitarity gives **exactly $3 \times (4^6 - 1) = 12{,}285$** UDC $[26,13]_4$ codes (`src/gen_udc26_and_eval.cpp`).

Quotienting by $\mathbb{F}_4^*$ scaling ($3$), cyclic shifts ($13$), multipliers $u \in (\mathbb{Z}/13\mathbb{Z})^*$ ($12$), Frobenius conjugation ($2$), and adjoint ($2$) yields **exactly $20$ canonical orbits**: $1$ trivial $d_C = 2$ orbit and **$19$ orbits with $d_C \ge 4$** (`data/udc26_orbits_d4.txt`). Exact enumeration of all $2^{24}$ elements of $S$ and $X_L S$ for each of the $19$ orbits yields **$0$ valid thresholded codes** with $q_* < 1$ under canonical $M_3$-preserving signs.

---

## 5. Witness Code (`submission/code.json`)

The unique $q_* = 3/7$ floor witness in the UDC $[30,15]_4$ family is $a = \texttt{000010000100002}$ ($e_6^5$, five disjoint copies of the $[6,3,4]_4$ hexacode), shortened at coordinate $0$ to $n = 29$ qubits (the maximum length permitted by PC-293). Because it decomposes strictly into one $[[5,1,3]]$ logical component and four disjoint $[[6,0,4]]$ stabilizer-state components, `verify_all.py` verifies all $2^{28}$ signed elements exactly via component factorization:
- $A(1/\sqrt{3}) = 524288 / 243 > 0$,
- $D(1/\sqrt{3}) = 0$, multiplicity $1$, $P_q'(1) = -262144/81 < 0$ (so $D > 0$ immediately below $q = 1$),
- $D(1/\sqrt{7}) = 0$,
- $0$ exact `Fraction` Sturm roots in $(3/7, 1)$, certifying `objective_interval = ["3/7", "3/7"]`.

We emphasize honestly that this witness is factorizable ($[[5,1,3]] \otimes [[6,0,4]]^{\otimes 4}$) and matches—does not beat—the Bravyi–Kitaev five-qubit record.
