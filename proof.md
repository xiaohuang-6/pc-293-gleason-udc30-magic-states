# Exact Coordinate-Average Gleason Cutoff Identities and Exhaustive Classification of Unitary Double-Circulant $[30,15]_4$ and $[26,13]_4$ Codes for PC-293

## 1. Setup and Scope

Let $C \subset \mathbb{F}_4^N$ be a Hermitian self-dual $[N, N/2]_4$ code ($N$ even) with Hamming weight enumerator
$$W_C(x, y) = \sum_{j=0}^{N/2} A_{2j}\, x^{N-2j} y^{2j}, \qquad A_0 = 1,\quad A_{2j} \in \mathbb{Z}_{\ge 0}.$$
Shortening $C$ at an individual coordinate $p \in \{0, \dots, N-1\}$ with canonical $M_3$-preserving signs $s(P) = (-1)^{\mathrm{wt}_N(P)/2}$ yields an $[[n, 1]]$ stabilizer code ($n = N - 1$) with stabilizer weight sum $A_{C,p}(t) = \sum_j (-1)^j S_{j,p} t^{2j}$ and logical-coset sum $B_{C,p}(t) = 3 \sigma \sum_{j \ge 1} (-1)^j X_{j,p} t^{2j-1}$ ($\sigma \in \{+1, -1\}$ fixed by the logical frame). Let $D_{C,p}(t) = B_{C,p}(t) - 3t A_{C,p}(t)$.

Define the **uniform coordinate averages** over all $N$ shortening coordinates:
$$\overline{S}_j = \frac{1}{N} \sum_{p=0}^{N-1} S_{j,p} = \left(1 - \frac{2j}{N}\right) A_{2j}, \qquad \overline{X}_j = \frac{1}{N} \sum_{p=0}^{N-1} X_{j,p} = \frac{2j}{3N} A_{2j},$$
with averaged polynomials $\overline{A}(t)$, $\overline{B}(t)$, and $\overline{D}(t) = \frac{1}{N} \sum_{p=0}^{N-1} D_{C,p}(t)$.

**Scope distinction (critical):** The identities $\overline{S}_j = (1 - 2j/N) A_{2j}$ and $\overline{X}_j = \frac{2j}{3N} A_{2j}$ hold for the **average over all shortening coordinates**, and coincide with the single-coordinate polynomials $(S_{j,p}, X_{j,p})$ **when all $N$ coordinates are equivalent** (for example, coordinate-transitive codes and every unitary double-circulant code proved in Section 3.2). They do **not** hold for an arbitrary individual shortening coordinate of a non-coordinate-equivalent code.

At the five-qubit Bravyi–Kitaev benchmark $q_{\mathrm{BK}} = 3/7$ ($t^2 = 1/7$), for $\sigma = +1$, the coordinate-averaged distillation difference satisfies
$$N \cdot 7^{N/2} \frac{\overline{D}(1/\sqrt{7})}{t} = \sum_{j=0}^{N/2} (-1)^j (20j - 3N)\, 7^{N/2 - j}\, A_{2j}.$$
For any individual valid code $(C, p)$, the physical threshold condition requires $A_{C,p}(1/\sqrt{3}) > 0$, $D_{C,p}(1/\sqrt{3}) = 0$, $D_{C,p} > 0$ immediately below $1/\sqrt{3}$, and no root of $D_{C,p}$ in $(1/\sqrt{7}, 1/\sqrt{3})$.

By Gleason's theorem for Hermitian self-dual $\mathbb{F}_4$-linear codes, $W_C(1, \sqrt{u})$ lies in the $\mathbb{Q}$-span of
$$P_1(u)^{N/2 - 3k} P_2(u)^k, \qquad 0 \le k \le \lfloor N/6 \rfloor,$$
where $P_1(u) = 1 + 3u$ and $P_2(u) = u(1 - u)^2$ ($u = y^2$).

*Single-coordinate behavior at $t = 1/\sqrt{3}$:* For any coordinate $p$, letting $C_0 = \{c \in C : c_p = 0\}$ and its Hermitian dual $C_0^\perp = C_{\setminus p}$ (punctured code), MacWilliams duality $W_{C_0}(1, y) = 2^{-N} W_{C_{\setminus p}}(1+3y, 1-y)$ at $y = i/\sqrt{3}$ yields $X_0 = \frac{1}{2} e^{i\pi(N-1)/3}(X_0 + i\sqrt{3} X_1)$, where $X_0 = A_{C,p}(1/\sqrt{3})$ and $X_1 = B_{C,p}(1/\sqrt{3})/(\sigma\sqrt{3})$. Taking real and imaginary parts shows that at **every** coordinate $p$:
- if $N \equiv 0 \pmod 6$, then $X_1 = X_0$ (so $D_{C,p}(1/\sqrt{3}) = 0$ for $\sigma = +1$);
- if $N \equiv 4 \pmod 6$, then $X_0 = X_1 = 0$ (so $A_{C,p}(1/\sqrt{3}) = B_{C,p}(1/\sqrt{3}) = 0$ identically; no pure-$T$ fixed point with $A_{C,p}(1/\sqrt{3}) > 0$ exists);
- if $N \equiv 2 \pmod 6$, then $X_1 = -X_0$ (so for $\sigma = +1$, $D_{C,p}(1/\sqrt{3}) = -2\sqrt{3} X_0$, while $\sigma = -1$ gives $D_{C,p}(1/\sqrt{3}) = 0$).

---

## 2. Theorem 1 — Exact Coordinate-Average Integer Identities at $q = 3/7$

Expanding $N \cdot 7^{N/2} \overline{D}(1/\sqrt{7})/t$ (for $\sigma = +1$) in the Gleason basis and eliminating the basis coefficients in terms of the low-weight counts $A_{2j}$ yields the following exact integer identities for the **uniform coordinate average** $\overline{D}(1/\sqrt{7})$ (and identically for every individual shortening coordinate $D_{C,p}(1/\sqrt{7})$ **only when all $N$ coordinates are equivalent**; machine-verified on every Gleason basis polynomial in `verify_all.py`):

| $N$ | $n = N-1$ | Automatic $\overline{D}(1/\sqrt{3})=0$ ($\sigma=+1$)? | Exact Identity for $N \cdot 7^{N/2} \overline{D}(1/\sqrt{7})/t$ |
| ---: | ---: | :---: | :--- |
| 6 | 5 | Yes | $7 \cdot 2^{6}\,(-A_2)$ |
| 12 | 11 | Yes | $7 \cdot 2^{13}\,(A_4 - 3 A_2 - 90 A_0)$ |
| 18 | 17 | Yes | $7 \cdot 2^{18}\,(189 A_2 + 8 A_4 - 3 A_6 - 918 A_0)$ |
| 24 | 23 | Yes | $7 \cdot 2^{23}\,(4246 A_2 + 72 A_4 - A_{10} - 3240 A_0)$ |
| 26 | 25 | No | $7 \cdot 2^{26}\,(1599 A_2 - 181 A_4 + 3 A_6 + A_8 - 16419 A_0)$ |
| 28 | 27 | Yes (also $\overline{A}(1/\sqrt{3})=0$) | $7 \cdot 2^{29}\,(1683 A_2 - 149 A_4 + 15 A_6 - A_8 - 15015 A_0)$ |
| 30 | 29 | Yes | $35 \cdot 2^{30}\,(2221 A_2 + 90 A_4 + 45 A_6 - A_{10} - 8100 A_0)$ |

For $N = 26$ ($\sigma = +1$), the averaged condition $\overline{D}(1/\sqrt{3}) = 0$ imposes the exact linear relation
$$A_8 = 117 A_0 + 132 A_2 + 9 A_4 + 6 A_6,$$
which reduces the $N = 26$ averaged cutoff expression to
$$26 \cdot 7^{13} \frac{\overline{D}(1/\sqrt{7})}{t} = 7 \cdot 2^{26}\,(1731 A_2 - 172 A_4 + 9 A_6 - 16302 A_0).$$

### Immediate Coordinate-Average Corollaries (Zero Floating Point)

Every inequality below bounds the **uniform coordinate average** $\overline{D}(1/\sqrt{7}) = \frac{1}{N} \sum_{p=0}^{N-1} D_{C,p}(1/\sqrt{7})$ (for $\sigma = +1$). Consequently, $\overline{D}(1/\sqrt{7}) < 0$ implies that **at least one** shortening coordinate satisfies $D_{C,p}(1/\sqrt{7}) < 0$, and that **every** shortening coordinate satisfies $D_{C,p}(1/\sqrt{7}) < 0$ when all $N$ coordinates are equivalent (such as coordinate-transitive or UDC codes). Except where a separate single-coordinate proof is noted, these corollaries do **not** rule out an individual non-equivalent shortening coordinate of a general code having $D_{C,p}(1/\sqrt{7}) \ge 0$.

1. **$N = 18$ ($n = 17$), $d_C \ge 6$:** Setting $A_2 = A_4 = 0$ gives $-3 A_6 - 918 A_0 < 0$. Thus every Hermitian self-dual $[18,9,\ge 6]_4$ code has $\overline{D}(1/\sqrt{7}) < 0$ (and $D_{C,p}(1/\sqrt{7}) < 0$ at every coordinate when all coordinates are equivalent). Single-coordinate exclusion for general non-equivalent codes is not claimed.
2. **$N = 24$ ($n = 23$), $d_C \ge 6$:** Both $A_6$ and $A_8$ vanish identically in the coordinate-average identity above. Setting $A_2 = A_4 = 0$ gives $-A_{10} - 3240 A_0 < 0$. Thus every Hermitian self-dual $[24,12,\ge 6]_4$ code has $\overline{D}(1/\sqrt{7}) < 0$ (and $D_{C,p}(1/\sqrt{7}) < 0$ at every coordinate when all coordinates are equivalent; tight at $e_6^4$: $A_4 = 180, A_{10} = 9720 \implies 72\cdot 180 - 9720 - 3240 = 0$). Single-coordinate exclusion for general non-equivalent codes is not claimed.
3. **$N = 26$ ($n = 25$), $d_C \ge 8$ ($\sigma = +1$):** Setting $A_2 = A_4 = A_6 = 0$ with $\overline{D}(1/\sqrt{3}) = 0$ uniquely fixes $A_8 = 117$ and yields $-16302 < 0$, so $\overline{D}(1/\sqrt{7}) < 0$ (and for $d_C = 6$, $\overline{D}(1/\sqrt{7}) \ge 0$ requires $A_6 \ge 1812$). Moreover, by the single-coordinate identity above ($26 \equiv 2 \pmod 6$), $\sigma = +1$ with $D_{C,p}(1/\sqrt{3}) = 0$ forces $A_{C,p}(1/\sqrt{3}) = 0$ at every coordinate (Theorem 3 checks both $\sigma = +1$ and $\sigma = -1$). Single-coordinate exclusion of $\sigma = -1$ general codes is not claimed.
4. **$N = 28$ ($n = 27$), $d_C \ge 8$:** Setting $A_2 = A_4 = A_6 = 0$ gives $-A_8 - 15015 A_0 < 0$, so $\overline{D}(1/\sqrt{7}) < 0$ (and for $d_C = 6$, $\overline{D}(1/\sqrt{7}) \ge 0$ requires $A_6 \ge 1001$). Separately, because $28 \equiv 4 \pmod 6$, the single-coordinate MacWilliams identity above gives $A_{C,p}(1/\sqrt{3}) = B_{C,p}(1/\sqrt{3}) = 0$ at every coordinate $p$ for every Hermitian self-dual $[28,14]_4$ code (so none has a pure-$T$ fixed point with $A_{C,p}(1/\sqrt{3}) > 0$).
5. **$N = 30$ ($n = 29$), $d_C \ge 8$, $d_C = 6$, and $d_C = 4$ (coordinate average):** The coefficient of $A_8$ vanishes identically in the coordinate-average identity!
   - If $d_C \ge 8$ ($A_2 = A_4 = A_6 = 0$), then $30 \cdot 7^{15} \overline{D}(1/\sqrt{7})/t = 35 \cdot 2^{30}\,(-A_{10} - 8100 A_0) < 0$. Thus every $[30,15,\ge 8]_4$ code has $\overline{D}(1/\sqrt{7}) < 0$ (and every coordinate has $D_{C,p}(1/\sqrt{7}) < 0$ when all coordinates are equivalent, including the coordinate-transitive extended quadratic-residue code $[30,15,12]_4$, matching Zurel, Jana, and de Silva, arXiv:2603.18560, Table 2: $p_* \approx 0.24190$, $q_* \approx 0.57471$). Single-coordinate exclusion for general non-equivalent $[30,15,\ge 8]_4$ codes is not claimed.
   - If $d_C = 6$ ($A_2 = A_4 = 0$), then $\overline{D}(1/\sqrt{7}) \ge 0 \iff 45 A_6 - A_{10} \ge 8100$, so **$A_6 \ge 180$** is necessary for $\overline{D}(1/\sqrt{7}) \ge 0$ (and for $D_{C,p}(1/\sqrt{7}) \ge 0$ on coordinate-equivalent codes). Single-coordinate exclusion of general non-equivalent $[30,15,6]_4$ codes with $A_6 < 180$ is not claimed.
   - If $d_C = 4$ ($A_2 = 0$), then $\overline{D}(1/\sqrt{7}) \ge 0 \iff 90 A_4 + 45 A_6 - A_{10} \ge 8100$, so **$2 A_4 + A_6 \ge 180$** is necessary for $\overline{D}(1/\sqrt{7}) \ge 0$ (and for $D_{C,p}(1/\sqrt{7}) \ge 0$ on coordinate-equivalent codes). **Correction (revision 1):** The earlier claim that *no* $[30,15,4]_4$ code with $2A_4 + A_6 < 180$ has $D_{C,p}(1/\sqrt{7}) \ge 0$ at any shortening coordinate is **false and withdrawn**, as shown explicitly in Section 2.1.

### 2.1 Explicit Counterexample at $N = 30$ with $2A_4 + A_6 = 108 < 180$

Let $C_{\mathrm{cex}} = e_6 \oplus (G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4) \subset \mathbb{F}_4^{30}$, the direct sum of:
- the hexacode $e_6 = [6,3,4]_4$ generated by $[I_3 \mid B_3]$ with rows `100111`, `010123`, `001132` (Hermitian self-dual, $W_{e_6}(x, y) = x^6 + 45 x^2 y^4 + 18 y^6$; all $6$ shortening coordinates produce the same $[[5,1,3]]$ enumerators $S_5 = [1, 0, 15, 0]$, $X_5 = [0, 0, 10, 6]$), and
- the $\mathbb{F}_4$-span $G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4$ of the extended binary Golay code $G_{24} = [24,12,8]_2$ (constructed explicitly as the extended quadratic-residue code $\widehat{\mathrm{QR}}_{23}$ spanned by the $23$ cyclic shifts of $\sum_{i \in \mathrm{QR}_{23}} x^i$ plus a parity bit at coordinate $23$).

Direct machine verification in `verify_all.py` (`verify_golay_hexacode_counterexample()`) establishes:
1. $G_{24}$ is binary doubly-even self-dual with weight distribution $\{0: 1,\; 8: 759,\; 12: 2576,\; 16: 759,\; 24: 1\}$. The $\mathrm{PSL}(2,23)$ generators $T: x \mapsto x+1 \pmod{23}$ (fixing $23$) and $S: x \mapsto -1/x \pmod{23}$ (swapping $0 \leftrightarrow 23$) preserve $G_{24}$ and act transitively on all $24$ coordinates.
2. For any $(u, v) \in G_{24}^2 \setminus \{(0,0)\}$, $\mathrm{wt}(u + \omega v) = |\mathrm{supp}(u) \cup \mathrm{supp}(v)| \ge \max(\mathrm{wt}(u), \mathrm{wt}(v)) \ge 8$, with equality iff $u, v$ are $\mathbb{F}_2$-dependent with octad support (since $d(G_{24}) = 8$ implies at most one codeword per octad). Thus $G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4$ is Hermitian self-dual $[24,12,8]_4$ with $A_0 = 1$, $A_2 = A_4 = A_6 = 0$, and $A_8 = 3 \cdot 759 = 2277$. By Gleason's theorem at $N = 24$, its entire weight enumerator is uniquely determined:
   $$W_{G_{24} \otimes \mathbb{F}_4} = [1, 0, 0, 0, 2277, 0, 220248, 1020096, 3895947, 6120576, 4462920, 1020096, 35055]$$
   (exact Hermitian MacWilliams invariance verified).
3. The direct sum $C_{\mathrm{cex}} = e_6 \oplus (G_{24} \otimes_{\mathbb{F}_2} \mathbb{F}_4)$ is Hermitian self-dual $[30,15,4]_4$ with exact weight enumerator $W_{C_{\mathrm{cex}}} = W_{e_6} \cdot W_{G_{24} \otimes \mathbb{F}_4}$, giving
   $$A_0 = 1,\quad A_2 = 0,\quad A_4 = 45,\quad A_6 = 18,\quad A_8 = 2277,\quad A_{10} = 0,$$
   so **$2A_4 + A_6 = 108 < 180$**.
4. **Shortening on a hexacode coordinate ($p \in \{0,\dots,5\}$):** Since both factors have only even-weight codewords, canonical signs $s(P_1 \otimes P_2) = (-1)^{(\mathrm{wt}(P_1)+\mathrm{wt}(P_2))/2} = s(P_1) s(P_2)$ factorize. Shortening yields $[[5,1,3]] \otimes [[24,0,8]]$, so $A_{C_{\mathrm{cex}},p}(t) = A_{[[5,1,3]]}(t)\, A_{[[24,0,8]]}(t)$ and $D_{C_{\mathrm{cex}},p}(t) = D_{[[5,1,3]]}(t)\, A_{[[24,0,8]]}(t)$. Exact `Fraction` Sturm verification shows $A_{[[24,0,8]]}(t) > 0$ throughout $[0, 1/\sqrt{3}]$ ($0$ roots in $(0, 1/\sqrt{3}]$, $A_{[[24,0,8]]}(1/\sqrt{3}) = 12845056/59049 > 0$), giving $A_{C_{\mathrm{cex}},p}(1/\sqrt{3}) = 102760448/177147 > 0$, $P_q'(1) = -51380224/59049 < 0$, **$D_{C_{\mathrm{cex}},p}(1/\sqrt{7}) = 0$**, $0$ Sturm roots in $(3/7, 1)$, and exact threshold **$q_* = 3/7$** (`objective_interval = ["3/7", "3/7"]`).
5. **Shortening on a Golay coordinate ($p \in \{6,\dots,29\}$):** All $24$ Golay coordinates are equivalent via $\langle T, S \rangle$, giving $[[6,0,4]] \otimes [[23,1,7]]$ with exact value
   $$\frac{D_{C_{\mathrm{cex}},p}(1/\sqrt{7})}{t} = -\frac{724775731200}{678223072849} < 0.$$
6. **Reconciliation with Theorem 1:** The uniform coordinate average over all $30$ coordinates is
   $$\frac{\overline{D}(1/\sqrt{7})}{t} = \frac{6}{30}\cdot 0 + \frac{24}{30}\cdot \left(-\frac{724775731200}{678223072849}\right) = -\frac{579820584960}{678223072849} = \frac{35 \cdot 2^{30}}{30 \cdot 7^{15}}(90 \cdot 45 + 45 \cdot 18 - 0 - 8100),$$
   matching Theorem 1 exactly ($90A_4 + 45A_6 - A_{10} - 8100 = -3240 < 0$).

---

## 3. Theorem 2 — Exhaustive Floor of Unitary Double-Circulant $[30,15]_4 \to [[29,1]]$

Consider all Hermitian self-dual unitary double-circulant (UDC) codes $C(a) = [I_{15} \mid A]$ over $\mathbb{F}_4$, where $A$ is a $15 \times 15$ circulant with first row $a \in \mathbb{F}_4^{15}$ satisfying $A A^\dagger = I_{15}$ (equivalently $a(x)\,a(x^{-1})^2 \equiv 1 \pmod{x^{15}-1}$).

### 3.1 Exact Enumeration

Because $4^2 - 1 = 15$, all $15$th roots of unity lie in $\mathbb{F}_{16}$, so $\mathbb{F}_4[x]/(x^{15}-1) \cong \mathbb{F}_4^3 \times \mathbb{F}_{16}^6$ via the Mattson–Solomon/DFT isomorphism:
- At the $3$ fixed frequencies $j \in \{0, 5, 10\}$ ($\hat{a}_j \in \mathbb{F}_4$), unitarity gives $\hat{a}_j^3 = 1$: $3^3 = 27$ choices.
- The $6$ quadratic orbits $\{1,4\}, \{2,8\}, \{3,12\}, \{6,9\}, \{7,13\}, \{11,14\}$ pair under $j \mapsto 13j \pmod{15}$ as $\{3,12\} \leftrightarrow \{6,9\}$, $\{1,4\} \leftrightarrow \{7,13\}$, and $\{2,8\} \leftrightarrow \{11,14\}$. Each pair satisfies $\hat{a}_{j_0} \hat{a}_{13 j_0}^8 = 1$, uniquely fixing $\hat{a}_{13 j_0} = \hat{a}_{j_0}^{13}$ for every $\hat{a}_{j_0} \in \mathbb{F}_{16}^*$: $15^3 = 3{,}375$ choices.

Thus there are **exactly $27 \times 3{,}375 = 91{,}125$** UDC $[30,15]_4$ codes (`src/gen_udc30.cpp` verifies unitarity on all $91{,}125$).

### 3.2 Coordinate Equivalence and Symmetry Quotient

1. **All 30 shortening coordinates are equivalent (so Theorem 1 applies to every individual coordinate $p$):** Cyclic shifts act transitively on $\{0,\dots,14\}$ and on $\{15,\dots,29\}$. Swapping the two blocks maps $[I_{15} \mid A] \mapsto [A \mid I_{15}] = [I_{15} \mid A^\dagger]$. Because $A$ is circulant, coordinate reversal $k \mapsto -k \pmod{15}$ (fixing coordinate $0$) maps $A$ to $A^T$, and Frobenius conjugation $c \mapsto c^2$ (preserving Hamming weights and $M_3$ symmetry) maps $A^T$ to $(A^T)^* = A^\dagger$. Hence shortening $C(a)$ at *any* coordinate $p \in \{0,\dots,29\}$ produces the exact same $(S_j, X_j)$ polynomials as shortening at $p = 0$, matching the uniform coordinate average $\overline{S}_j = (1 - 2j/30) A_{2j}$, $\overline{X}_j = (2j/90) A_{2j}$ identically. Therefore $D_{C(a),p}(t) = \overline{D}_{C(a)}(t)$ for every $p \in \{0,\dots,29\}$, and Theorem 1 applies verbatim to every individual shortened UDC $[30,15]_4$ code.
2. **Quotient group:** Quotienting by $\mathbb{F}_4^*$ scaling ($3$), cyclic shifts ($15$), multipliers $u \in (\mathbb{Z}/15\mathbb{Z})^*$ ($8$), Frobenius conjugation ($2$), and adjoint $A \mapsto A^\dagger$ ($2$) reduces all $91{,}125$ codes to **exactly $166$ canonical orbits**:
   - $1$ trivial orbit with $d_C = 2$ ($a = \texttt{100000000000000}$: $15$ disjoint Bell pairs, shortening to $[[1,1]]$ plus $14$ ancilla pairs, identity map $f(t)=t$).
   - **$165$ canonical orbits without weight-$2$ words ($d_C \ge 4$)** (`data/udc30_orbits_d4.txt`).

### 3.3 Exact Exhaustive Classification of All 165 Orbits ($d_C \ge 4$)

Every codeword $(u, uA)$ of weight $\le 6$ satisfies $\min(\mathrm{wt}(u), \mathrm{wt}(uA)) \le 3$. Using `src/udc30_a246.cpp`, we enumerate all $4{,}425$ projective vectors of weight $\le 3$ on each side to obtain exact $(A_2, A_4, A_6)$ for all $165$ orbits:

- **$141$ orbits have $d_C \ge 6$** ($A_2 = A_4 = 0$), including $45$ with $d_C \ge 8$ ($A_6 = 0$). The maximum $A_6$ among all $141$ is $105 < 180$. Because all $30$ coordinates are equivalent (Section 3.2), Theorem 1 (Corollary 5) applies to every shortening coordinate and proves $D_{C(a),p}(1/\sqrt{7}) < 0$ strictly for all $141$ orbits.
- **$10$ orbits have $d_C = 4$ with $A_4 = 45, A_6 = 30$**, so $2 A_4 + A_6 = 120 < 180$. Again by coordinate equivalence (Section 3.2), Theorem 1 (Corollary 5) applies to every shortening coordinate and proves $D_{C(a),p}(1/\sqrt{7}) < 0$ strictly for all $10$ orbits.
- **$14$ remaining orbits satisfy $2 A_4 + A_6 \ge 180$**. Every single one has either $3$-periodic or $5$-periodic block structure (or is monomial-equivalent to $J_{15} + \omega I_{15}$), so its exact weight enumerator $A_0, A_2, \dots, A_{30}$ is computed from scratch by exact transfer-matrix / block dynamic programming in `verify_all.py` and checked for exact Hermitian MacWilliams invariance $W_C(x, y) = 2^{-15} W_C(x+3y, x-y)$ on all $16$ even degrees:

| Canonical representative $a$ | Structure | $A_4$ | $A_6$ | $A_{10}$ | $90A_4+45A_6-A_{10}-8100$ | Status (every coord $p$) |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| `000010000100002` | $e_6^5$ | 225 | 90 | 16200 | $0$ | Exact $q_* = 3/7$ (`L2`) |
| `000010001100011` | mod-5 DP | 45 | 270 | 24129 | $-16029$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `000010001200023` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `000010002100021` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `000010002300012` | mod-5 DP | 45 | 270 | 23400 | $-15300$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `001001001001002` | $e_{10}^3$ (mod-3 DP) | 90 | 900 | 54324 | $-13824$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `001011011011011` | mod-3 DP | 90 | 555 | 47034 | $-22059$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `001021021021021` | mod-3 DP | 90 | 555 | 47034 | $-22059$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `011011011011211` | mod-3 DP | 90 | 555 | 44730 | $-19755$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `012012012012112` | mod-3 DP | 90 | 555 | 44730 | $-19755$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `111111111111112` | $J_{15}+\omega I_{15}$ | 315 | 2730 | 180180 | $-37080$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `112112112112113` | mod-3 DP | 90 | 180 | 28980 | $-20880$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `112112112112122` | mod-3 DP | 90 | 180 | 28980 | $-20880$ | $D_{C,p}(1/\sqrt{7}) < 0$ |
| `112132132132132` | $\cong J_{15}+\omega I_{15}$ | 315 | 2730 | 180180 | $-37080$ | $D_{C,p}(1/\sqrt{7}) < 0$ |

Hence **no** UDC $[30,15]_4$ code without weight-$2$ words beats $q_* = 3/7$ under canonical $M_3$-preserving signs at any shortening coordinate $p \in \{0,\dots,29\}$ ($0$ beating $3/7$, $1$ attaining $3/7$: $e_6^5$).

---

## 4. Theorem 3 — Exhaustive Classification of Unitary Double-Circulant $[26,13]_4 \to [[25,1]]$

Over $\mathbb{F}_4[x]/(x^{13}-1) \cong \mathbb{F}_4 \times \mathbb{F}_{4^6} \times \mathbb{F}_{4^6}$, the $2$-adic Frobenius $2^6 \equiv -1 \pmod{13}$ is even, so Hermitian conjugation swaps the two degree-$6$ cyclotomic cosets $\{1,4,3,12,9,10\} \leftrightarrow \{2,8,6,11,5,7\}$. Thus unitarity gives **exactly $3 \times (4^6 - 1) = 12{,}285$** UDC $[26,13]_4$ codes (`src/gen_udc26_and_eval.cpp`).

By the same cyclic-shift, block-swap, reversal, and Frobenius-conjugation argument as Section 3.2, all $26$ shortening coordinates of every UDC $[26,13]_4$ code are equivalent. Quotienting by $\mathbb{F}_4^*$ scaling ($3$), cyclic shifts ($13$), multipliers $u \in (\mathbb{Z}/13\mathbb{Z})^*$ ($12$), Frobenius conjugation ($2$), and adjoint ($2$) yields **exactly $20$ canonical orbits**: $1$ trivial $d_C = 2$ orbit and **$19$ orbits with $d_C \ge 4$** (`data/udc26_orbits_d4.txt`). Exact enumeration of all $2^{24}$ elements of $S$ and $X_L S$ (checking both $\sigma = +1$ and $\sigma = -1$) at coordinate $0$—and hence equivalently at every shortening coordinate $p \in \{0,\dots,25\}$—yields **$0$ valid thresholded codes** with $q_* < 1$ under canonical $M_3$-preserving signs.

---

## 5. Witness Code (`submission/code.json`)

The unique $q_* = 3/7$ floor witness in the UDC $[30,15]_4$ family is $a = \texttt{000010000100002}$ ($e_6^5$, five disjoint copies of the $[6,3,4]_4$ hexacode), shortened at coordinate $0$ to $n = 29$ qubits (the maximum length permitted by PC-293). Because it decomposes strictly into one $[[5,1,3]]$ logical component and four disjoint $[[6,0,4]]$ stabilizer-state components, `verify_all.py` verifies all $2^{28}$ signed elements exactly via component factorization:
- $A(1/\sqrt{3}) = 524288 / 243 > 0$,
- $D(1/\sqrt{3}) = 0$, multiplicity $1$, $P_q'(1) = -262144/81 < 0$ (so $D > 0$ immediately below $q = 1$),
- $D(1/\sqrt{7}) = 0$,
- $0$ exact `Fraction` Sturm roots in $(3/7, 1)$, certifying `objective_interval = ["3/7", "3/7"]`.

We emphasize honestly that this witness is factorizable ($[[5,1,3]] \otimes [[6,0,4]]^{\otimes 4}$) and matches—does not beat—the Bravyi–Kitaev five-qubit record.
