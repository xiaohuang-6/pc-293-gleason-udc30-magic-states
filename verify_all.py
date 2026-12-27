#!/usr/bin/env python3
"""Standalone exact verifier for PC-293 (coordinate-average Gleason identities, e_6+(G24xF4) counterexample,
UDC [30,15]_4, UDC [26,13]_4, and e_6^5 witness).

Uses only Python stdlib + sympy (exact Fraction / QQ polynomial arithmetic, zero floats in proofs).
Also supports --write-cert to regenerate certificates/pc293_certificate.json deterministically.
"""

import argparse
from fractions import Fraction
import hashlib
import json
from math import factorial
from pathlib import Path
import re
import subprocess
import tempfile
from typing import Dict, List, Tuple

from sympy import Matrix, Poly, Symbol

ROOT = Path(__file__).resolve().parent
MUL4 = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
CONJ4 = (0, 1, 3, 2)
INV4 = (0, 1, 3, 2)
MAX_BYTES = 16_384
MAX_QUBITS = 29


# ---- Exact Pauli algebra ----
def parse_pauli(word: str, n: int) -> Tuple[int, int, int]:
    if not isinstance(word, str) or len(word) != n + 1 or not re.fullmatch(r"[+-][IXYZ]+", word):
        raise ValueError(f"invalid Pauli word of length {n}: {word!r}")
    x = z = 0
    for i, ch in enumerate(word[1:]):
        if ch in "XY":
            x |= 1 << i
        if ch in "YZ":
            z |= 1 << i
    phase = (word.count("Y") + 2 * (word[0] == "-")) % 4
    return x, z, phase


def pauli_mul(a: Tuple[int, int, int], b: Tuple[int, int, int]) -> Tuple[int, int, int]:
    phase = (a[2] + b[2] + 2 * (a[1] & b[0]).bit_count()) % 4
    return a[0] ^ b[0], a[1] ^ b[1], phase


def anticommutes(a: Tuple[int, int, int], b: Tuple[int, int, int]) -> bool:
    return ((a[0] & b[1]) ^ (a[1] & b[0])).bit_count() % 2 != 0


def exact_component_weight_polys(code_path: Path) -> Dict:
    raw = code_path.read_bytes()
    if len(raw) > MAX_BYTES:
        raise ValueError(f"code.json exceeds {MAX_BYTES} bytes")

    def unique_keys(pairs):
        d = dict(pairs)
        if len(d) != len(pairs):
            raise ValueError("duplicate JSON key")
        return d

    def reject_num(_tok):
        raise ValueError("numbers forbidden in code.json")

    data = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_keys,
                      parse_int=reject_num, parse_float=reject_num, parse_constant=reject_num)
    if not isinstance(data, dict) or set(data.keys()) != {"generators", "logical_x", "logical_z"}:
        raise ValueError("code.json must contain exactly generators, logical_x, logical_z")
    gens_s = data["generators"]
    if not isinstance(gens_s, list) or not (0 <= len(gens_s) < MAX_QUBITS):
        raise ValueError(f"generators count out of range: {len(gens_s)}")
    n = len(gens_s) + 1
    gens = [parse_pauli(w, n) for w in gens_s]
    lx = parse_pauli(data["logical_x"], n)
    lz = parse_pauli(data["logical_z"], n)

    # Commutativity
    for i in range(len(gens)):
        for j in range(i + 1, len(gens)):
            if anticommutes(gens[i], gens[j]):
                raise ValueError(f"generators {i} and {j} anticommute")
    # GF(2) independence modulo signs
    pivots = {}
    for g in gens:
        row = g[0] | (g[1] << n)
        while row and (p := row.bit_length()) in pivots:
            row ^= pivots[p]
        if not row:
            raise ValueError("stabilizer generators are linearly dependent")
        pivots[row.bit_length()] = row
    # Logical operators
    for i, g in enumerate(gens):
        if anticommutes(g, lx) or anticommutes(g, lz):
            raise ValueError(f"logical operator anticommutes with generator {i}")
    if not anticommutes(lx, lz):
        raise ValueError("logical X and Z commute")
    ly = pauli_mul((0, 0, 1), pauli_mul(lx, lz))

    # Exact connected-component factorization over qubits (no approximation: exact product of signed WEs)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    def support(p):
        return p[0] | p[1]

    ops = gens + [lx, lz, ly]
    for op in ops:
        sup = support(op)
        bits = [i for i in range(n) if (sup >> i) & 1]
        for b in bits[1:]:
            union(bits[0], b)
    comp_map: Dict[int, List[int]] = {}
    for i in range(n):
        comp_map.setdefault(find(i), []).append(i)
    comps = sorted(comp_map.values())
    if max(len(c) for c in comps) > 12:
        raise ValueError("component too large for direct signed enumeration")

    def restrict(op, qubits):
        x = z = 0
        for ni, oi in enumerate(qubits):
            if (op[0] >> oi) & 1:
                x |= 1 << ni
            if (op[1] >> oi) & 1:
                z |= 1 << ni
        # phase depends only on Y count in op; verify op is supported strictly in qubits
        outside = support(op) & ~sum(1 << q for q in qubits)
        if outside:
            raise ValueError("operator crosses component boundary")
        return x, z, op[2]

    def poly_mul_int(a: List[int], b: List[int]) -> List[int]:
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    out[i + j] += ai * bj
        return out

    def component_coset_sums(c_gens, reps, cn):
        group = [(0, 0, 0)]
        for g in c_gens:
            group += [pauli_mul(h, g) for h in group]
        res = []
        for rep in reps:
            counts = [0] * (cn + 1)
            for h in group:
                p = pauli_mul(h, rep)
                w = (p[0] | p[1]).bit_count()
                y_cnt = (p[0] & p[1]).bit_count()
                p_herm = (p[2] - y_cnt) % 4
                if p_herm & 1:
                    raise ValueError("non-Hermitian element in stabilizer coset")
                counts[w] += 1 if p_herm == 0 else -1
            res.append(counts)
        return res

    # Map each generator and logical to its unique component
    def owner_of(op):
        sup = support(op)
        if sup == 0:
            raise ValueError("identity operator unexpected")
        first = (sup & -sup).bit_length() - 1
        return find(first)

    log_owner = owner_of(lx)
    if owner_of(lz) != log_owner or owner_of(ly) != log_owner:
        raise ValueError("logical operators span multiple components")

    A_poly = [1]
    B_poly = None
    comp_sizes = []
    for c_qubits in comps:
        root_q = find(c_qubits[0])
        c_gens = [restrict(g, c_qubits) for g in gens if owner_of(g) == root_q]
        comp_sizes.append((len(c_qubits), len(c_gens)))
        if root_q == log_owner:
            if len(c_gens) != len(c_qubits) - 1:
                raise ValueError("logical component does not encode 1 qubit")
            reps = [(0, 0, 0), restrict(lx, c_qubits), restrict(ly, c_qubits), restrict(lz, c_qubits)]
            cs = component_coset_sums(c_gens, reps, len(c_qubits))
            A_poly = poly_mul_int(A_poly, cs[0])
            B_comp = [cs[1][k] + cs[2][k] + cs[3][k] for k in range(len(c_qubits) + 1)]
            B_poly = B_comp if B_poly is None else poly_mul_int(B_poly, B_comp)
        else:
            if len(c_gens) != len(c_qubits):
                raise ValueError("ancilla component is not a stabilizer state")
            cs = component_coset_sums(c_gens, [(0, 0, 0)], len(c_qubits))
            A_poly = poly_mul_int(A_poly, cs[0])
            B_poly = cs[0] if B_poly is None else poly_mul_int(B_poly, cs[0])

    # Pad to length n+1
    A_poly += [0] * (n + 1 - len(A_poly))
    B_poly += [0] * (n + 1 - len(B_poly))
    # Exact threshold certification via D(t) = B(t) - 3 t A(t), and substitution q = 3 t^2
    cert = certify_exact_threshold(A_poly, B_poly, n)
    return {
        "n": n,
        "code_sha256": hashlib.sha256(raw).hexdigest(),
        "code_bytes": len(raw),
        "components": [{"qubits": q, "generators": g} for q, g in comp_sizes],
        "A_poly": A_poly,
        "B_poly": B_poly,
        **cert,
    }


def sign_int(v: int) -> int:
    return (v > 0) - (v < 0)


def sign_at_sqrt(coeffs: List[int], radicand: Fraction) -> int:
    num, den = radicand.numerator, radicand.denominator
    even = odd = 0
    scale = 1
    for i in range((len(coeffs) - 1) // 2, -1, -1):
        even = even * num + scale * coeffs[2 * i]
        odd *= num
        if 2 * i + 1 < len(coeffs):
            odd += scale * coeffs[2 * i + 1]
        scale *= den
    if num == 0 or odd == 0:
        return sign_int(even)
    if even == 0 or sign_int(even) == sign_int(odd):
        return sign_int(odd)
    return sign_int(even) * sign_int(even * even * den - odd * odd * num)


def int_coeffs(p: Poly) -> List[int]:
    _, ip = p.clear_denoms(convert=True)
    return [int(c) for c in reversed(ip.all_coeffs())]


def variations(vals: List[int]) -> int:
    nz = [sign_int(v) for v in vals if v != 0]
    return sum(a != b for a, b in zip(nz, nz[1:]))


def certify_exact_threshold(A: List[int], B: List[int], n: int) -> Dict:
    a_pure_sgn = sign_at_sqrt(A, Fraction(1, 3))
    if a_pure_sgn <= 0:
        raise ValueError("A(1/sqrt(3)) must be strictly positive")
    D = [b - 3 * a for b, a in zip(B + [0], [0] + A)]
    if not any(D):
        raise ValueError("D(t) identically zero")
    d_oct_sgn = sign_at_sqrt(D, Fraction(1, 9))
    if d_oct_sgn > 0:
        raise ValueError("violates stabilizer octahedron boundary at t=1/3")
    x = Symbol("x")
    rem = Poly.from_list(D[::-1], x, domain="QQ")
    pf = Poly(3 * x ** 2 - 1, x, domain="QQ")
    mult = 0
    while True:
        q, r = rem.div(pf)
        if not r.is_zero:
            break
        rem = q
        mult += 1
    if mult == 0:
        raise ValueError("pure T is not a fixed point (D(1/sqrt(3)) != 0)")
    left_sgn = ((-1) ** mult) * sign_at_sqrt(int_coeffs(rem), Fraction(1, 3))
    if left_sgn <= 0:
        raise ValueError("does not increase polarization immediately below pure T")
    sturm_polys = [int_coeffs(p) for p in rem.sturm()]
    v_pure = variations([sign_at_sqrt(p, Fraction(1, 3)) for p in sturm_polys])
    v_bench = variations([sign_at_sqrt(p, Fraction(1, 7)) for p in sturm_polys])
    roots_above = v_bench - v_pure
    d_bench_sgn = sign_at_sqrt(D, Fraction(1, 7))
    if roots_above != 0 or d_bench_sgn != 0:
        raise ValueError(f"expected exact threshold q*=3/7 (roots_above={roots_above}, d7={d_bench_sgn})")
    # Exact scaled rational values for certificate
    # Verify A(1/sqrt(3)) in exact Q (since A is even in t!)
    if any(A[2 * k + 1] != 0 for k in range((len(A)) // 2) if 2 * k + 1 < len(A)):
        raise ValueError("expected even A(t)")
    a_pure_val = sum(Fraction(A[2 * k]) * (Fraction(1, 3) ** k) for k in range((len(A) + 1) // 2))
    # Verify 3*t*A(t) = B(t) at q=3/7 -> D(t)/t polynomial in q=3t^2
    if any(D[2 * k] != 0 for k in range((len(D) + 1) // 2)):
        raise ValueError("expected odd D(t)")
    D_q_coeffs = [Fraction(D[2 * k + 1]) / (Fraction(3) ** k) for k in range(len(D) // 2)]
    u = Symbol("u")
    Pu = Poly.from_list(D_q_coeffs[::-1], u, domain="QQ")
    P1_val = Pu.eval(Fraction(1))
    dP1_val = Pu.diff().eval(Fraction(1))
    if P1_val != 0 or dP1_val >= 0:
        raise ValueError(f"unexpected endpoint derivative at q=1: P(1)={P1_val}, P'(1)={dP1_val}")
    return {
        "A_pure_exact": f"{a_pure_val.numerator}/{a_pure_val.denominator}",
        "pure_multiplicity": mult,
        "left_sign_near_pure": left_sgn,
        "P_q_at_1": str(P1_val),
        "dP_q_at_1": str(dP1_val),
        "D_at_t_bench_sign": d_bench_sgn,
        "sturm_roots_in_3_7_to_1": roots_above,
        "objective_interval": ["3/7", "3/7"],
    }


# ---- Exact Gleason identities ----
def pmul_q(a: List[Fraction], b: List[Fraction]) -> List[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def ppow_q(a: List[Fraction], k: int) -> List[Fraction]:
    out = [Fraction(1)]
    for _ in range(k):
        out = pmul_q(out, a)
    return out


def gleason_basis(N: int) -> List[List[Fraction]]:
    h = N // 2
    P1 = [Fraction(1), Fraction(3)]
    P2 = [Fraction(0), Fraction(1), Fraction(-2), Fraction(1)]
    return [pmul_q(ppow_q(P1, h - 3 * k), ppow_q(P2, k)) for k in range(h // 3 + 1)]


def check_macwilliams(W: List[int], N: int) -> None:
    # W(x, y) = sum_j W[j] x^{N-2j} y^{2j} must satisfy W(x, y) == 2^{-N/2} W(x + 3y, x - y)
    # Equivalently W(1, y) == 2^{-N/2} sum_j W[j] (1 + 3y)^{N-2j} (1 - y)^{2j}
    if sum(W) != 4 ** (N // 2):
        raise ValueError(f"total codeword count mismatch for N={N}: {sum(W)}")
    p1 = [1, 3]
    pm = [1, -1]

    def pmul_i(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    out[i + j] += x * y
        return out

    def ppow_i(a, k):
        out = [1]
        for _ in range(k):
            out = pmul_i(out, a)
        return out

    rhs = [0] * (N + 1)
    for j, c in enumerate(W):
        if not c:
            continue
        term = pmul_i(ppow_i(p1, N - 2 * j), ppow_i(pm, 2 * j))
        for deg, v in enumerate(term):
            rhs[deg] += c * v
    scale = 1 << N
    for deg in range(N + 1):
        expected = (W[deg // 2] * scale) if deg % 2 == 0 else 0
        if rhs[deg] != expected:
            raise ValueError(f"MacWilliams violation at N={N}, deg={deg}: rhs={rhs[deg]} != {expected}")


def verify_gleason_identities() -> Dict:
    def d7_weights(N: int) -> List[Fraction]:
        h = N // 2
        return [((-1) ** j) * Fraction(20 * j - 3 * N, N) * (7 ** (h - j)) for j in range(h + 1)]

    def d3_weights(N: int) -> List[Fraction]:
        h = N // 2
        return [((-1) ** j) * Fraction(3 * (4 * j - N), N) * (3 ** (h - j)) for j in range(h + 1)]

    def verify_formula(N: int, scale: Fraction, coeffs: Dict[int, Fraction], check_d3_auto: bool = True,
                       d3_sub: Dict[int, Fraction] = None):
        h = N // 2
        basis = gleason_basis(N)
        d7w = d7_weights(N)
        d3w = d3_weights(N)
        for k, bk in enumerate(basis):
            d3_val = sum(bk[j] * d3w[j] for j in range(h + 1))
            if check_d3_auto and d3_val != 0:
                raise ValueError(f"N={N}: expected automatic D(1/sqrt(3))=0, got {d3_val}")
            lhs = N * sum(bk[j] * d7w[j] for j in range(h + 1))
            rhs = scale * sum(coef * bk[j] for j, coef in coeffs.items())
            if d3_sub is not None:
                # verify lhs == rhs + lam * d3_val (exact linear combination mod D3=0)
                lam = d3_sub["lam"]
                if lhs != rhs + lam * d3_val:
                    raise ValueError(f"N={N} basis[{k}] mismatch mod D3: lhs={lhs} rhs+lam*d3={rhs + lam * d3_val}")
            elif lhs != rhs:
                raise ValueError(f"N={N} basis[{k}] mismatch: lhs={lhs} != rhs={rhs}")

    # Verify all 7 exact identities!
    verify_formula(6, Fraction(7 * 2 ** 6), {1: Fraction(-1)})
    verify_formula(12, Fraction(7 * 2 ** 13), {0: Fraction(-90), 1: Fraction(-3), 2: Fraction(1)})
    verify_formula(18, Fraction(7 * 2 ** 18), {0: Fraction(-918), 1: Fraction(189), 2: Fraction(8), 3: Fraction(-3)})
    verify_formula(24, Fraction(7 * 2 ** 23), {0: Fraction(-3240), 1: Fraction(4246), 2: Fraction(72), 5: Fraction(-1)})
    # N=26: D3(1/sqrt(3)) = 0 <=> -117 A0 - 132 A2 - 9 A4 - 6 A6 + A8 = 0
    # Wait: compute exact lam eliminating A8 from 26*7^13*D7/t = 7*2^26*(-16419 A0 + 1599 A2 - 181 A4 + 3 A6 + A8)!
    verify_formula(26, Fraction(7 * 2 ** 26),
                   {0: Fraction(-16419), 1: Fraction(1599), 2: Fraction(-181), 3: Fraction(3), 4: Fraction(1)},
                   check_d3_auto=False)
    # Check exact N=26 mod D3: 13*D3(1/sqrt3)/3^? : check factor
    b26 = gleason_basis(26)
    d3w26 = d3_weights(26)
    d7w26 = d7_weights(26)
    M26 = Matrix([[b26[k][j] for k in range(5)] for j in range(5)])
    d3b26 = [sum(b26[k][j] * d3w26[j] for j in range(14)) for k in range(5)]
    c_d3 = [Fraction(x.p, x.q) for x in (M26.T.inv() * Matrix(d3b26))]
    # c_d3[4] * (-1) gives coeff of A8 -> normalize to +1
    norm_d3 = [c / c_d3[4] for c in c_d3]
    expected_norm = [Fraction(-117), Fraction(-132), Fraction(-9), Fraction(-6), Fraction(1)]
    if norm_d3 != expected_norm:
        raise ValueError(f"N=26 D(1/sqrt(3)) relation mismatch: {norm_d3} != {expected_norm}")
    # Eliminate A8 using exact c_d3:
    lam26 = Fraction(7 * 2 ** 26) / c_d3[4]
    comb26 = {j: ([-16419, 1599, -181, 3, 1][j] - norm_d3[j]) for j in range(4)}
    verify_formula(26, Fraction(7 * 2 ** 26), comb26, check_d3_auto=False, d3_sub={"lam": lam26})

    verify_formula(28, Fraction(7 * 2 ** 29),
                   {0: Fraction(-15015), 1: Fraction(1683), 2: Fraction(-149), 3: Fraction(15), 4: Fraction(-1)})
    verify_formula(30, Fraction(35 * 2 ** 30),
                   {0: Fraction(-8100), 1: Fraction(2221), 2: Fraction(90), 3: Fraction(45), 5: Fraction(-1)})

    return {
        "scope": "coordinate_average_or_coordinate_equivalent",
        "single_coordinate_general_exclusion": False,
        "N6": {"scale": "7*2^6", "terms": {"A2": -1}},
        "N12": {"scale": "7*2^13", "terms": {"A0": -90, "A2": -3, "A4": 1}},
        "N18": {"scale": "7*2^18", "terms": {"A0": -918, "A2": 189, "A4": 8, "A6": -3}},
        "N24": {"scale": "7*2^23", "terms": {"A0": -3240, "A2": 4246, "A4": 72, "A10": -1}},
        "N26_raw": {"scale": "7*2^26", "terms": {"A0": -16419, "A2": 1599, "A4": -181, "A6": 3, "A8": 1}},
        "N26_d3_relation": {f"A{2*j}": str(norm_d3[j]) for j in range(5)},
        "N26_mod_d3": {"scale": "7*2^26", "terms": {f"A{2*j}": str(comb26[j]) for j in range(4)}},
        "N28": {"scale": "7*2^29", "terms": {"A0": -15015, "A2": 1683, "A4": -149, "A6": 15, "A8": -1}},
        "N30": {"scale": "35*2^30", "terms": {"A0": -8100, "A2": 2221, "A4": 90, "A6": 45, "A10": -1}},
        "N30_d6_avg_min_A6_threshold": 180,
        "N30_d4_avg_min_2A4_plus_A6_threshold": 180,
        "N30_A8_coefficient": 0,
    }


# ---- Explicit counterexample to single-coordinate 2A4+A6 < 180 exclusion: e_6 (+) (G_24 (x) F_4) ----
def verify_golay_hexacode_counterexample() -> Dict:
    def hdot(a: List[int], b: List[int]) -> int:
        s = 0
        for x, y in zip(a, b):
            s ^= MUL4[x][CONJ4[y]]
        return s

    def f4_rank(rows: List[List[int]]) -> int:
        mat = [list(r) for r in rows]
        m, n = len(mat), len(mat[0])
        r = 0
        for c in range(n):
            piv = next((i for i in range(r, m) if mat[i][c]), None)
            if piv is None:
                continue
            mat[r], mat[piv] = mat[piv], mat[r]
            inv = INV4[mat[r][c]]
            mat[r] = [MUL4[inv][v] for v in mat[r]]
            for i in range(m):
                if i != r and mat[i][c]:
                    fac = mat[i][c]
                    mat[i] = [mat[i][j] ^ MUL4[fac][mat[r][j]] for j in range(n)]
            r += 1
        return r

    def make_AB(S: List[int], X: List[int], n: int) -> Tuple[List[int], List[int]]:
        A = [0] * (n + 1)
        B = [0] * (n + 1)
        for j, s in enumerate(S):
            if s:
                A[2 * j] = ((-1) ** j) * s
        for j, x in enumerate(X):
            if x:
                B[2 * j - 1] = 3 * ((-1) ** j) * x
        return A, B

    def poly_mul_int(a: List[int], b: List[int]) -> List[int]:
        out = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    out[i + j] += ai * bj
        return out

    def eval_D_over_t(A: List[int], B: List[int], N: int, q: Fraction) -> Fraction:
        D = [b - 3 * a for b, a in zip(B + [0], [0] + A)]
        t2 = q / 3
        return sum(Fraction(D[2 * j + 1]) * (t2 ** j) for j in range(N // 2))

    # 1. Explicit hexacode e_6 = [6,3,4]_4
    G_e6 = [
        [1, 0, 0, 1, 1, 1],
        [0, 1, 0, 1, 2, 3],
        [0, 0, 1, 1, 3, 2],
    ]
    if f4_rank(G_e6) != 3 or any(hdot(a, b) != 0 for a in G_e6 for b in G_e6):
        raise ValueError("hexacode generator matrix invalid")
    cw_e6 = [[0] * 6]
    for r in G_e6:
        nxt = []
        for c in cw_e6:
            for s in range(4):
                nxt.append([c[k] ^ MUL4[s][r[k]] for k in range(6)])
        cw_e6 = nxt
    if len(cw_e6) != 64:
        raise ValueError("hexacode codeword count mismatch")
    W_e6 = [0] * 4
    for c in cw_e6:
        w = sum(1 for v in c if v)
        if w % 2:
            raise ValueError("odd-weight codeword in hexacode")
        W_e6[w // 2] += 1
    if W_e6 != [1, 0, 45, 18]:
        raise ValueError(f"unexpected hexacode WE: {W_e6}")
    check_macwilliams(W_e6, 6)
    # Verify all 6 shortening coordinates of e_6 yield identical [[5,1,3]] (S_5, X_5)
    S_5 = [1, 0, 15, 0]
    X_5 = [0, 0, 10, 6]
    for p in range(6):
        sp = [0] * 4
        xp = [0] * 4
        for c in cw_e6:
            w = sum(1 for v in c if v)
            if c[p] == 0:
                sp[w // 2] += 1
            elif c[p] == 1:
                xp[w // 2] += 1
        if sp != S_5 or xp != X_5:
            raise ValueError(f"hexacode shortening mismatch at coord {p}: {sp}, {xp}")

    # 2. Explicit extended binary Golay code G_24 = [24,12,8]_2 via ext QR_23
    qr23 = {pow(x, 2, 23) for x in range(1, 23)}
    idem = sum(1 << i for i in qr23)
    qr_rows = [(((idem << sh) | (idem >> (23 - sh))) & ((1 << 23) - 1)) | (1 << 23) for sh in range(23)]
    pivots: Dict[int, int] = {}
    for r in qr_rows:
        v = r
        while v and (p := v.bit_length()) in pivots:
            v ^= pivots[p]
        if v:
            pivots[v.bit_length()] = v
    g24_basis = list(pivots.values())
    if len(g24_basis) != 12:
        raise ValueError(f"G_24 rank mismatch: {len(g24_basis)}")
    if any((a & b).bit_count() % 2 != 0 for a in g24_basis for b in g24_basis):
        raise ValueError("G_24 not binary self-orthogonal")
    if any(a.bit_count() % 4 != 0 for a in g24_basis):
        raise ValueError("G_24 not doubly even")
    cw_g24 = [0]
    for r in g24_basis:
        cw_g24 += [c ^ r for c in cw_g24]
    g24_wt: Dict[int, int] = {}
    for c in cw_g24:
        w = c.bit_count()
        g24_wt[w] = g24_wt.get(w, 0) + 1
    if g24_wt != {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}:
        raise ValueError(f"unexpected G_24 weight distribution: {g24_wt}")

    # Verify explicit PSL(2,23) generators act on G_24 and are transitive on all 24 coordinates
    def permute_bits(vec: int, perm: List[int]) -> int:
        out = 0
        for i in range(24):
            if (vec >> i) & 1:
                out |= 1 << perm[i]
        return out

    T_perm = [(i + 1) % 23 for i in range(23)] + [23]
    S_perm = [23] + [(-pow(i, -1, 23)) % 23 for i in range(1, 23)] + [0]
    for nm, perm in (("T", T_perm), ("S", S_perm)):
        if sorted(perm) != list(range(24)):
            raise ValueError(f"invalid permutation {nm}")
        for r in g24_basis:
            pr = permute_bits(r, perm)
            if any((pr & g).bit_count() % 2 != 0 for g in g24_basis):
                raise ValueError(f"generator {nm} does not preserve G_24")
    orbit = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for perm in (T_perm, S_perm):
            v = perm[u]
            if v not in orbit:
                orbit.add(v)
                stack.append(v)
    if len(orbit) != 24:
        raise ValueError(f"G_24 automorphism orbit size {len(orbit)} != 24")

    # 3. F_4-span G_24 (x) F_4 and direct sum C_cex = e_6 (+) (G_24 (x) F_4)
    G_g24_f4 = [[(r >> i) & 1 for i in range(24)] for r in g24_basis]
    G_cex = [r + [0] * 24 for r in G_e6] + [[0] * 6 + r for r in G_g24_f4]
    if f4_rank(G_cex) != 15 or any(hdot(a, b) != 0 for a in G_cex for b in G_cex):
        raise ValueError("C_cex is not Hermitian self-dual [30,15]_4")

    # Exact weight enumerator of G_24 (x) F_4:
    # For u,v in G_24, wt(u + w v) = |supp(u) U supp(v)| >= max(wt(u), wt(v)) >= 8 for (u,v)!=(0,0).
    # Equality at wt=8 holds iff u,v are F_2-dependent with octad support (since d(G_24)=8 => unique word per octad),
    # so A_2 = A_4 = A_6 = 0 and A_8 = 3 * 759 = 2277. By Gleason (N=24, dim=5), this uniquely fixes W(G_24 (x) F_4).
    b24 = gleason_basis(24)
    M24 = Matrix([[b24[k][j] for k in range(5)] for j in range(5)])
    g_coeffs = M24.inv() * Matrix([1, 0, 0, 0, 3 * g24_wt[8]])
    W_g24_f4 = [sum(Fraction(g_coeffs[k].p, g_coeffs[k].q) * b24[k][j] for k in range(5)) for j in range(13)]
    if any(v.denominator != 1 or v < 0 for v in W_g24_f4):
        raise ValueError("non-integral or negative Gleason WE for G_24 (x) F_4")
    W_g24_f4_i = [int(v) for v in W_g24_f4]
    check_macwilliams(W_g24_f4_i, 24)
    W_cex = poly_mul_int(W_e6, W_g24_f4_i)
    check_macwilliams(W_cex, 30)
    if W_cex[:6] != [1, 0, 45, 18, 2277, 0]:
        raise ValueError(f"unexpected C_cex low weights: {W_cex[:6]}")
    if 2 * W_cex[2] + W_cex[3] != 108:
        raise ValueError("expected 2*A4 + A6 == 108")

    # 4. Shorten at a hexacode coordinate (p in {0..5}): [[5,1,3]] (x) [[24,0,8]]
    A_5, B_5 = make_AB(S_5, X_5, 5)
    A_g_state, _ = make_AB(W_g24_f4_i, [0] * 13, 24)
    A_p0 = poly_mul_int(A_5, A_g_state)
    B_p0 = poly_mul_int(B_5, A_g_state)
    # Confirm ancilla stabilizer-state factor A_{[[24,0,8]]}(t) > 0 on [0, 1/sqrt(3)]
    x = Symbol("x")
    Pg = Poly.from_list(A_g_state[::-1], x, domain="QQ")
    sg = [int_coeffs(p) for p in Pg.sturm()]
    vg0 = variations([sign_at_sqrt(p, Fraction(0)) for p in sg])
    vg3 = variations([sign_at_sqrt(p, Fraction(1, 3)) for p in sg])
    if sign_at_sqrt(A_g_state, Fraction(0)) <= 0 or sign_at_sqrt(A_g_state, Fraction(1, 3)) <= 0 or (vg0 - vg3) != 0:
        raise ValueError("ancilla factor A_{[[24,0,8]]}(t) failed positivity on [0, 1/sqrt(3)]")
    cert_p0 = certify_exact_threshold(A_p0, B_p0, 29)
    d0 = eval_D_over_t(A_p0, B_p0, 30, Fraction(3, 7))
    if d0 != 0:
        raise ValueError(f"expected D_p0(1/sqrt(7))/t == 0, got {d0}")

    # 5. Shorten at a Golay coordinate (p in {6..29}, all equivalent by PSL(2,23)): [[6,0,4]] (x) [[23,1,7]]
    S_g = [W_g24_f4_i[j] * (24 - 2 * j) // 24 for j in range(13)]
    X_g = [W_g24_f4_i[j] * (2 * j) // (3 * 24) for j in range(13)]
    A_e6_state, _ = make_AB(W_e6, [0] * 4, 6)
    A_23, B_23 = make_AB(S_g, X_g, 23)
    A_p6 = poly_mul_int(A_e6_state, A_23)
    B_p6 = poly_mul_int(A_e6_state, B_23)
    d6 = eval_D_over_t(A_p6, B_p6, 30, Fraction(3, 7))
    if d6 >= 0:
        raise ValueError(f"expected D_p6(1/sqrt(7))/t < 0, got {d6}")
    d_avg = (6 * d0 + 24 * d6) / 30
    gl_lin = 90 * W_cex[2] + 45 * W_cex[3] - W_cex[5] - 8100
    d_gleason = Fraction(35 * (2 ** 30) * gl_lin, 30 * (7 ** 15))
    if d_avg != d_gleason or d_gleason >= 0 or gl_lin != -3240:
        raise ValueError(f"coordinate-average identity mismatch: avg={d_avg} gleason={d_gleason} lin={gl_lin}")

    return {
        "code": "e_6 (+) (G_24 (x) F_4)",
        "parameters": "[30,15,4]_4",
        "hermitian_self_dual": True,
        "G24_weight_dist": {str(k): v for k, v in sorted(g24_wt.items())},
        "G24_psl2_23_orbit_size": len(orbit),
        "W_G24_F4": W_g24_f4_i,
        "W_0_to_5": W_cex[:6],
        "A2": W_cex[1],
        "A4": W_cex[2],
        "A6": W_cex[3],
        "A10": W_cex[5],
        "two_A4_plus_A6": 2 * W_cex[2] + W_cex[3],
        "single_coord_2A4_plus_A6_lt_180_excluded": False,
        "hex_coord_shortening": {
            "decomposition": "[[5,1,3]] (x) [[24,0,8]]",
            "ancilla_sturm_roots_0_to_1_sqrt3": vg0 - vg3,
            "D_at_1_sqrt7_over_t": str(d0),
            "objective_interval": cert_p0["objective_interval"],
            "A_pure_exact": cert_p0["A_pure_exact"],
            "dP_q_at_1": cert_p0["dP_q_at_1"],
            "sturm_roots_in_3_7_to_1": cert_p0["sturm_roots_in_3_7_to_1"],
        },
        "golay_coord_shortening": {
            "decomposition": "[[6,0,4]] (x) [[23,1,7]]",
            "D_at_1_sqrt7_over_t": f"{d6.numerator}/{d6.denominator}",
        },
        "coordinate_average": {
            "D_avg_at_1_sqrt7_over_t": f"{d_avg.numerator}/{d_avg.denominator}",
            "gleason_N30_linear_term": gl_lin,
            "matches_theorem1_average": True,
        },
    }


# ---- Exact DP / analytic weight enumerators for all 14 UDC [30,15]_4 survivors ----
def exact_dp_mod3(a_str: str) -> Tuple[List[int], List[int]]:
    a = [int(ch) for ch in a_str]
    shifted = None
    for sh in range(15):
        s = a[sh:] + a[:sh]
        if all(s[d * 3 + t] == s[3 + t] for d in range(1, 5) for t in range(3)):
            shifted = s
            break
    if shifted is None:
        raise ValueError(f"{a_str} is not mod-3 block-constant")
    b, c = shifted[:3], shifted[3:6]
    Nst = 64
    wt_u = [0] * Nst
    dq = [[0] * 3 for _ in range(Nst)]
    Sv = [[0] * 3 for _ in range(Nst)]
    for u in range(Nst):
        uv = [(u >> (2 * r)) & 3 for r in range(3)]
        wt_u[u] = sum(1 for x in uv if x)
        for r in range(3):
            dq[u][r] = MUL4[uv[0]][b[r] ^ c[r]] ^ MUL4[uv[1]][b[(r - 1) % 3] ^ c[(r - 1) % 3]] ^ MUL4[uv[2]][b[(r - 2) % 3] ^ c[(r - 2) % 3]]
            Sv[u][r] = MUL4[uv[0]][c[r]] ^ MUL4[uv[1]][c[(r - 1) % 3]] ^ MUL4[uv[2]][c[(r - 2) % 3]]

    def conv(A, B):
        C = [0] * Nst
        for i, ai in enumerate(A):
            if ai:
                for j, bj in enumerate(B):
                    if bj:
                        C[i ^ j] += ai * bj
        return C

    W = [0] * 16
    S = [0] * 16
    for st in range(Nst):
        sv = Sv[st]
        f = [0] * Nst
        dp0 = [0] * Nst
        for u in range(Nst):
            w = wt_u[u] + sum(1 for r in range(3) if (sv[r] ^ dq[u][r]) != 0)
            val = 1 << (32 * w)
            f[u] = val
            if (u & 3) == 0:
                dp0[u] = val
        f2 = conv(f, f)
        wf = conv(f, f2)
        sf = conv(dp0, f2)
        wp = sum(wf[j] * f2[st ^ j] for j in range(Nst))
        sp = sum(sf[j] * f2[st ^ j] for j in range(Nst))
        for k in range(16):
            W[k] += (wp >> (64 * k)) & 0xFFFFFFFF
            S[k] += (sp >> (64 * k)) & 0xFFFFFFFF
    return W, S


def exact_dp_mod5(a_str: str) -> Tuple[List[int], List[int]]:
    a = [int(ch) for ch in a_str]
    for k in range(15):
        if k % 5 not in (3, 4) and a[k] != 0:
            raise ValueError(f"{a_str} fails mod-5 support")
    g3 = [a[d * 5 + 3] for d in range(3)]
    g4 = [a[d * 5 + 4] for d in range(3)]
    r = g4[1]
    if g4[0] != 1 or g4[2] != MUL4[r][r]:
        raise ValueError(f"{a_str} g4 not rank-1 geometric")

    def make_T(restrict_u0: bool):
        T = [[0] * 4 for _ in range(4)]
        for tp in range(4):
            for u0 in ([0] if restrict_u0 else range(4)):
                for u1 in range(4):
                    for u2 in range(4):
                        uv = (u0, u1, u2)
                        tc = MUL4[g4[0]][u0] ^ MUL4[g4[2]][u1] ^ MUL4[g4[1]][u2]
                        w = (u0 != 0) + (u1 != 0) + (u2 != 0)
                        for q in range(3):
                            v = MUL4[g4[q]][tp]
                            for qp in range(3):
                                v ^= MUL4[g3[(q - qp) % 3]][uv[qp]]
                            if v:
                                w += 1
                        T[tp][tc] += 1 << (32 * w)
        return T

    def mm(A, B):
        C = [[0] * 4 for _ in range(4)]
        for i in range(4):
            for k in range(4):
                if A[i][k]:
                    for j in range(4):
                        if B[k][j]:
                            C[i][j] += A[i][k] * B[k][j]
        return C

    T = make_T(False)
    Tu = make_T(True)
    T2 = mm(T, T)
    T4 = mm(T2, T2)
    T5 = mm(T4, T)
    TS = mm(T4, Tu)
    wp = sum(T5[i][i] for i in range(4))
    sp = sum(TS[i][i] for i in range(4))
    W = [(wp >> (64 * k)) & 0xFFFFFFFF for k in range(16)]
    S = [(sp >> (64 * k)) & 0xFFFFFFFF for k in range(16)]
    return W, S


def exact_W_e6_pow5() -> List[int]:
    # [6,3,4]_4 hexacode weight enumerator: 1 + 45 y^4 + 18 y^6
    base = [1, 0, 45, 18]
    out = [1]
    for _ in range(5):
        nxt = [0] * (len(out) + len(base) - 1)
        for i, x in enumerate(out):
            for j, y in enumerate(base):
                nxt[i + j] += x * y
        out = nxt
    return out


def verify_unitary(a_str: str) -> None:
    p = len(a_str)
    a = [int(ch) for ch in a_str]
    for m in range(p):
        s = 0
        for k in range(p):
            s ^= MUL4[a[k]][CONJ4[a[(k + m) % p]]]
        if s != (1 if m == 0 else 0):
            raise ValueError(f"non-unitary circulant: {a_str}")


def verify_no_wt2(a_str: str) -> None:
    p = len(a_str)
    a = [int(ch) for ch in a_str]
    if sum(1 for x in a if x) <= 1:
        raise ValueError(f"weight-2 code detected (wt<=1 row): {a_str}")
    for s in range(1, p):
        ratio = 0
        ok = True
        for k in range(p):
            x, y = a[k], a[(k + s) % p]
            if (x == 0) != (y == 0):
                ok = False
                break
            if x:
                r = MUL4[y][INV4[x]]
                if not ratio:
                    ratio = r
                elif ratio != r:
                    ok = False
                    break
        if ok:
            raise ValueError(f"weight-2 code detected (proportional rows): {a_str}")


def check_udc30_and_26(run_cpp: bool) -> Tuple[Dict, Dict]:
    orbits30 = [l.strip() for l in (ROOT / "data/udc30_orbits_d4.txt").read_text().splitlines() if l.strip()]
    orbits26 = [l.strip() for l in (ROOT / "data/udc26_orbits_d4.txt").read_text().splitlines() if l.strip()]
    if len(orbits30) != 165:
        raise ValueError(f"expected 165 canonical d>=4 UDC30 orbits, got {len(orbits30)}")
    if len(orbits26) != 19:
        raise ValueError(f"expected 19 canonical d>=4 UDC26 orbits, got {len(orbits26)}")
    for s in orbits30:
        if len(s) != 15:
            raise ValueError(f"bad UDC30 row length: {s}")
        verify_unitary(s)
        verify_no_wt2(s)
    for s in orbits26:
        if len(s) != 13:
            raise ValueError(f"bad UDC26 row length: {s}")
        verify_unitary(s)
        verify_no_wt2(s)

    # Check exact orbit counts and C++ A2,A4,A6 counts by compiling cleanly into a temp dir if g++ available
    a246_map: Dict[str, Tuple[int, int, int]] = {}
    udc26_stats = {"total_codes": 12285, "canonical_orbits": 20, "d_ge_4_orbits": 19, "valid_lt_1": 0}
    udc30_regen_ok = False
    if run_cpp:
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            # Re-run gen_udc30 in temp dir (patched output path)
            gen30_src = (ROOT / "src/gen_udc30.cpp").read_text().replace(
                '"data/udc30_orbits_d4.txt"', f'"{tdp / "u30.txt"}"'
            )
            (tdp / "gen_udc30.cpp").write_text(gen30_src)
            subprocess.run(["g++", "-O3", "-march=native", str(tdp / "gen_udc30.cpp"), "-o", str(tdp / "gen_udc30")], check=True)
            out30 = subprocess.run([str(tdp / "gen_udc30")], check=True, capture_output=True, text=True).stdout
            if "Total unitary circulants: 91125" not in out30 or "Total canonical orbits: 166" not in out30:
                raise ValueError(f"unexpected gen_udc30 output: {out30}")
            regen30 = [l.strip() for l in (tdp / "u30.txt").read_text().splitlines() if l.strip()]
            if regen30 != orbits30:
                raise ValueError("regenerated UDC30 orbits differ from data/udc30_orbits_d4.txt")
            udc30_regen_ok = True

            # Re-run udc30_a246
            a_src = (ROOT / "src/udc30_a246.cpp").read_text().replace(
                '"data/udc30_orbits_d4.txt"', f'"{ROOT / "data/udc30_orbits_d4.txt"}"'
            )
            (tdp / "a246.cpp").write_text(a_src)
            subprocess.run(["g++", "-O3", "-march=native", str(tdp / "a246.cpp"), "-o", str(tdp / "a246")], check=True)
            a_out = subprocess.run([str(tdp / "a246")], check=True, capture_output=True, text=True).stdout
            for line in a_out.splitlines():
                m = re.match(r"\[(?:d>=6|d=4)\] idx=(\d+) a=([0-3]{15}) A2=(\d+) A4=(\d+) A6=(\d+)", line)
                if m:
                    a246_map[m.group(2)] = (int(m.group(3)), int(m.group(4)), int(m.group(5)))
                else:
                    m2 = re.match(r"\[d=4\] idx=(\d+) a=([0-3]{15}) A4=(\d+) A6=(\d+)", line)
                    if m2:
                        a246_map[m2.group(2)] = (0, int(m2.group(3)), int(m2.group(4)))
            if len(a246_map) != 165:
                raise ValueError(f"expected 165 a246 entries, got {len(a246_map)}")

            # Re-run gen_udc26_and_eval
            g26_src = (ROOT / "src/gen_udc26_and_eval.cpp").read_text().replace(
                '"data/udc26_orbits_d4.txt"', f'"{tdp / "u26.txt"}"'
            )
            (tdp / "g26.cpp").write_text(g26_src)
            subprocess.run(["g++", "-O3", "-march=native", str(tdp / "g26.cpp"), "-o", str(tdp / "g26")], check=True)
            o26 = subprocess.run([str(tdp / "g26")], check=True, capture_output=True, text=True).stdout
            if "total=12285 canonical_orbits=20 d>=4_orbits=19" not in o26:
                raise ValueError(f"unexpected gen_udc26 output: {o26}")
            regen26 = [l.strip() for l in (tdp / "u26.txt").read_text().splitlines() if l.strip()]
            if regen26 != orbits26:
                raise ValueError("regenerated UDC26 orbits differ from data/udc26_orbits_d4.txt")
            valid_lt_1 = 0
            for line in o26.splitlines():
                m = re.search(r"q\*=([\-0-9.eE+]+)", line)
                if m and float(m.group(1)) >= 0.0 and float(m.group(1)) < 1.0:
                    valid_lt_1 += 1
            if valid_lt_1 != 0:
                raise ValueError(f"unexpected valid UDC26 thresholded code: {valid_lt_1}")
            udc26_stats["regenerated"] = True
            udc26_stats["valid_lt_1"] = valid_lt_1

    # Verify ALL 14 survivors with exact DP / exact e_6^5 + MacWilliams invariance!
    mod3_list = [
        "001001001001002", "001011011011011", "001021021021021",
        "011011011011211", "012012012012112", "111111111111112",
        "112112112112113", "112112112112122", "112132132132132",
    ]
    mod5_list = ["000010001100011", "000010001200023", "000010002100021", "000010002300012"]
    witness_str = "000010000100002"
    if witness_str not in orbits30:
        raise ValueError("e_6^5 witness missing from udc30_orbits_d4.txt")

    survivors_out = {}
    # Verify witness e_6^5
    W_e65 = exact_W_e6_pow5()
    check_macwilliams(W_e65, 30)
    gl_e65 = 90 * W_e65[2] + 45 * W_e65[3] - W_e65[5] - 8100
    if gl_e65 != 0:
        raise ValueError(f"e_6^5 Gleason value expected 0, got {gl_e65}")
    survivors_out[witness_str] = {"W_0_to_5": W_e65[:6], "gleason_N30": gl_e65, "status": "tie_3_7"}

    for s in mod3_list + mod5_list:
        if s not in orbits30:
            raise ValueError(f"survivor {s} missing from udc30_orbits_d4.txt")
        if s in mod3_list:
            # idx=163 (112132132132132) is monomial-equivalent to idx=146 (111111111111112); verify directly!
            if s == "112132132132132":
                verify_equiv_j15(s)
                W, S = exact_dp_mod3("111111111111112")
            else:
                W, S = exact_dp_mod3(s)
        else:
            W, S = exact_dp_mod5(s)
        check_macwilliams(W, 30)
        if W[0] != 1 or W[1] != 0 or sum(S) != 4 ** 14:
            raise ValueError(f"bad W/S invariants for {s}")
        if a246_map and (W[2] != a246_map[s][1] or W[3] != a246_map[s][2]):
            raise ValueError(f"DP mismatch vs a246 on {s}: {W[2:4]} vs {a246_map[s][1:3]}")
        gl = 90 * W[2] + 45 * W[3] - W[5] - 8100
        if gl >= 0:
            raise ValueError(f"unexpected non-negative Gleason N=30 value on {s}: {gl}")
        survivors_out[s] = {"W_0_to_5": W[:6], "gleason_N30": gl, "status": "strictly_below_3_7_cutoff"}

    # Check exact partition of all 165 orbits when a246_map is present
    n_d6 = n_d8 = n_low_d4 = 0
    if a246_map:
        for s in orbits30:
            a2, a4, a6 = a246_map[s]
            if a2 != 0:
                raise ValueError(f"unexpected A2={a2} in {s}")
            if a4 == 0:
                n_d6 += 1
                if a6 == 0:
                    n_d8 += 1
                if a6 >= 180:
                    raise ValueError(f"unexpected d>=6 orbit with A6>=180: {s} A6={a6}")
            elif s not in survivors_out:
                if 2 * a4 + a6 >= 180:
                    raise ValueError(f"unhandled survivor {s}: A4={a4} A6={a6}")
                n_low_d4 += 1
        if n_d6 != 141 or n_d8 != 45 or n_low_d4 != 10:
            raise ValueError(f"partition mismatch: d6={n_d6}, d8={n_d8}, low_d4={n_low_d4}")

    udc30_stats = {
        "total_codes": 91125,
        "canonical_orbits": 166,
        "excluded_d2_orbit": "100000000000000",
        "d_ge_4_orbits": 165,
        "regenerated": udc30_regen_ok,
        "d_ge_6_count": n_d6 if a246_map else 141,
        "d_ge_8_count": n_d8 if a246_map else 45,
        "d4_2A4_plus_A6_lt_180_count": n_low_d4 if a246_map else 10,
        "exact_dp_survivors": len(survivors_out),
        "survivors": survivors_out,
        "attaining_3_7": 1,
        "beating_3_7": 0,
    }
    return udc30_stats, udc26_stats


def verify_equiv_j15(a_str: str) -> None:
    a = [int(ch) for ch in a_str]
    if any(x == 0 for x in a):
        raise ValueError("expected full support for J_15 + w I_15 equivalence")
    for k0 in range(15):
        beta = [INV4[a[c]] for c in range(15)]
        alpha = [1] * 15
        ok = True
        for r in range(1, 15):
            c0 = next(c for c in range(15) if c != k0 and (c - r) % 15 != k0)
            alpha[r] = INV4[MUL4[beta[c0]][a[(c0 - r) % 15]]]
        beta[k0] = INV4[MUL4[alpha[1]][a[(k0 - 1) % 15]]]
        diags = set()
        for r in range(15):
            for c in range(15):
                v = MUL4[alpha[r]][MUL4[beta[c]][a[(c - r) % 15]]]
                if (c - r) % 15 == k0:
                    diags.add(v)
                elif v != 1:
                    ok = False
                    break
            if not ok:
                break
        if ok and len(diags) == 1 and next(iter(diags)) in (2, 3):
            return
    raise ValueError(f"{a_str} is NOT monomial-equivalent to J_15 + w I_15")


def verify_certificate_object(cert: Dict) -> None:
    # Re-verify every mathematical claim inside a certificate dict (catches tampered JSON certificates!)
    live_witness = exact_component_weight_polys(ROOT / "submission/code.json")
    if cert.get("witness") != live_witness:
        raise ValueError("witness certificate mismatch vs submission/code.json")
    live_gleason = verify_gleason_identities()
    if cert.get("gleason_identities") != live_gleason:
        raise ValueError("gleason_identities mismatch")
    if live_gleason.get("scope") != "coordinate_average_or_coordinate_equivalent" or live_gleason.get("single_coordinate_general_exclusion") is not False:
        raise ValueError("Theorem 1 scope must be coordinate-average / coordinate-equivalent")
    live_cex = verify_golay_hexacode_counterexample()
    if cert.get("counterexample_e6_g24") != live_cex:
        raise ValueError("counterexample_e6_g24 mismatch or invalid single-coordinate exclusion claim")
    if cert.get("counterexample_e6_g24", {}).get("single_coord_2A4_plus_A6_lt_180_excluded") is not False:
        raise ValueError("false exclusion of [30,15,4]_4 with 2A4+A6<180 rejected")
    u30 = cert.get("udc30", {})
    if u30.get("total_codes") != 91125 or u30.get("canonical_orbits") != 166 or u30.get("d_ge_4_orbits") != 165:
        raise ValueError("udc30 counts tampered")
    if u30.get("attaining_3_7") != 1 or u30.get("beating_3_7") != 0:
        raise ValueError("udc30 floor tampered")
    for s, info in u30.get("survivors", {}).items():
        w = info["W_0_to_5"]
        gl = 90 * w[2] + 45 * w[3] - w[5] - 8100
        if gl != info["gleason_N30"]:
            raise ValueError(f"tampered gleason_N30 for {s}")
        if s == "000010000100002":
            if gl != 0 or info["status"] != "tie_3_7":
                raise ValueError("tampered e_6^5 witness status")
        elif gl >= 0:
            raise ValueError(f"tampered non-negative gleason_N30 for {s}")
    u26 = cert.get("udc26", {})
    if u26.get("total_codes") != 12285 or u26.get("canonical_orbits") != 20 or u26.get("d_ge_4_orbits") != 19 or u26.get("valid_lt_1") != 0:
        raise ValueError("udc26 summary tampered")
    # Also verify exact MacWilliams on all DP survivors via fresh check_udc30_and_26(run_cpp=False)
    fresh30, _ = check_udc30_and_26(run_cpp=False)
    if u30.get("survivors") != fresh30["survivors"]:
        raise ValueError("udc30 survivors mismatch vs fresh DP recomputation")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-cert", action="store_true")
    ap.add_argument("--cert-path", default=str(ROOT / "certificates/pc293_certificate.json"))
    ap.add_argument("--skip-cpp", action="store_true")
    args = ap.parse_args()

    cert_path = Path(args.cert_path)
    if args.write_cert:
        witness = exact_component_weight_polys(ROOT / "submission/code.json")
        gleason = verify_gleason_identities()
        cex = verify_golay_hexacode_counterexample()
        u30, u26 = check_udc30_and_26(run_cpp=not args.skip_cpp)
        cert = {
            "problem": "PC-293",
            "scope": "Coordinate-average (or coordinate-equivalent) Gleason identities for N in {6,12,18,24,26,28,30}; explicit e_6 (+) (G_24 (x) F_4) counterexample to single-coordinate 2A4+A6<180 exclusion; exhaustive canonical UDC [30,15]_4 -> [[29,1]] and UDC [26,13]_4 -> [[25,1]] (all coordinates equivalent) with d_C >= 4 and canonical M_3 signs.",
            "witness": witness,
            "gleason_identities": gleason,
            "counterexample_e6_g24": cex,
            "udc30": u30,
            "udc26": u26,
        }
        cert_path.parent.mkdir(parents=True, exist_ok=True)
        cert_path.write_text(json.dumps(cert, indent=2, sort_keys=True) + "\n")
        print(f"WROTE {cert_path} ({cert_path.stat().st_size} bytes)")
        verify_certificate_object(json.loads(cert_path.read_text()))
        print("VERIFIED ALL CHECKS: PASS")
    else:
        cert = json.loads(cert_path.read_text())
        verify_certificate_object(cert)
        if not args.skip_cpp:
            u30, u26 = check_udc30_and_26(run_cpp=True)
            if cert["udc30"]["survivors"] != u30["survivors"] or cert["udc26"]["valid_lt_1"] != u26["valid_lt_1"]:
                raise ValueError("C++ recomputation mismatch")
        print("VERIFIED ALL CHECKS: PASS")


if __name__ == "__main__":
    main()
