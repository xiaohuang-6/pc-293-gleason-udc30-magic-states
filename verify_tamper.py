#!/usr/bin/env python3
"""20-case adversarial tamper test suite for PC-293 verify_all.py."""

import copy
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_all as va  # noqa: E402


def expect_fail(name: str, fn) -> bool:
    try:
        fn()
    except Exception as exc:
        print(f"[PASS-REJECTED] {name}: {type(exc).__name__}: {str(exc)[:100]}")
        return True
    print(f"[FAIL-ACCEPTED] {name}: unexpectedly passed!")
    return False


def main():
    base_code = json.loads((ROOT / "submission/code.json").read_text())
    base_cert = json.loads((ROOT / "certificates/pc293_certificate.json").read_text())

    results = []

    def test_code(name, mutator):
        def run():
            c = copy.deepcopy(base_code)
            mutator(c)
            with tempfile.TemporaryDirectory() as td:
                p = Path(td) / "code.json"
                p.write_text(json.dumps(c))
                va.exact_component_weight_polys(p)
        results.append(expect_fail(name, run))

    def test_cert(name, mutator):
        def run():
            c = copy.deepcopy(base_cert)
            mutator(c)
            va.verify_certificate_object(c)
        results.append(expect_fail(name, run))

    # 1. Flip a generator sign inside the logical [[5,1,3]] component (shares support with logical_x)
    def flip_logical_comp_gen(c):
        lsup = {i for i, ch in enumerate(c["logical_x"][1:]) if ch != "I"}
        for idx, g in enumerate(c["generators"]):
            gsup = {i for i, ch in enumerate(g[1:]) if ch != "I"}
            if gsup & lsup:
                c["generators"][idx] = ("-" if g[0] == "+" else "+") + g[1:]
                return
        raise RuntimeError("no generator overlaps logical_x")
    test_code("01_flip_gen_sign", flip_logical_comp_gen)
    # 2. Non-commuting generators (mutate first non-I Pauli of generator 0 to a different Pauli)
    def make_noncommuting(c):
        g0 = list(c["generators"][0])
        for idx in range(1, len(g0)):
            if g0[idx] != "I":
                g0[idx] = "Z" if g0[idx] == "X" else "X"
                break
        c["generators"][0] = "".join(g0)
    test_code("02_noncommuting_gens", make_noncommuting)
    # 3. Linearly dependent generators
    test_code("03_dependent_gens", lambda c: c["generators"].__setitem__(1, c["generators"][0]))
    # 4. Commuting logical X and Z
    test_code("04_commuting_logicals", lambda c: c.__setitem__("logical_z", c["logical_x"]))
    # 5. Logical outside centralizer
    test_code("05_logical_outside_centralizer", lambda c: c.__setitem__("logical_x", "+X" + c["logical_x"][2:]))
    # 6. Wrong logical frame (negate both X and Z keeps Y=+Y -> breaks M3 fixed point!)
    test_code("06_wrong_logical_frame", lambda c: c.update({"logical_x": "-" + c["logical_x"][1:], "logical_z": "-" + c["logical_z"][1:]}))
    # 7. Extra key in code.json
    test_code("07_extra_json_key", lambda c: c.__setitem__("bonus", "+I" * 29))
    # 8. Invalid numeric field in code.json
    results.append(expect_fail("08_numeric_json_value", lambda: _check_raw('{"generators":[],"logical_x":"+X","logical_z":1}')))
    # 9. Non-unitary circulant in UDC30
    results.append(expect_fail("09_non_unitary_udc30", lambda: va.verify_unitary("100000000000001")))
    # 10. Weight-2 code accepted as d>=4
    results.append(expect_fail("10_wt2_bell_pairs", lambda: va.verify_no_wt2("100000000000000")))
    # 11. Corrupted MacWilliams weight enumerator
    def bad_mw():
        w = va.exact_W_e6_pow5()
        w[2] += 1
        va.check_macwilliams(w, 30)
    results.append(expect_fail("11_macwilliams_corrupted", bad_mw))
    # 12. Forged Gleason N=30 value in certificate
    test_cert("12_forged_gleason_N30", lambda c: c["udc30"]["survivors"]["001001001001002"].__setitem__("gleason_N30", 100))
    # 13. Forged UDC30 orbit count
    test_cert("13_forged_udc30_count", lambda c: c["udc30"].__setitem__("d_ge_4_orbits", 164))
    # 14. Forged beating_3_7 flag
    test_cert("14_forged_beating_flag", lambda c: c["udc30"].__setitem__("beating_3_7", 1))
    # 15. Forged objective_interval bracket
    test_cert("15_forged_interval", lambda c: c["witness"].__setitem__("objective_interval", ["2/5", "2/5"]))
    # 16. Forged UDC26 valid_lt_1
    test_cert("16_forged_udc26_valid", lambda c: c["udc26"].__setitem__("valid_lt_1", 1))
    # 17. Forged counterexample hexacode-coordinate threshold
    test_cert("17_forged_cex_threshold", lambda c: c["counterexample_e6_g24"]["hex_coord_shortening"].__setitem__("D_at_1_sqrt7_over_t", "-1"))
    # 18. False single-coordinate exclusion of [30,15,4]_4 with 2A4+A6 < 180
    test_cert("18_false_2A4_plus_A6_lt_180_exclusion", lambda c: c["counterexample_e6_g24"].__setitem__("single_coord_2A4_plus_A6_lt_180_excluded", True))
    # 19. Forged Theorem 1 scope claiming single-coordinate exclusion for general codes
    test_cert("19_forged_theorem1_scope", lambda c: c["gleason_identities"].__setitem__("scope", "all_single_coordinates"))
    # 20. Forged Golay-coordinate value breaking Theorem 1 coordinate-average identity
    test_cert("20_forged_cex_golay_avg", lambda c: c["counterexample_e6_g24"]["golay_coord_shortening"].__setitem__("D_at_1_sqrt7_over_t", "0/1"))

    passed = sum(results)
    print(f"TAMPER SUITE: {passed}/{len(results)} REJECTED")
    if passed != len(results):
        sys.exit(1)


def _check_raw(txt: str):
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "code.json"
        p.write_text(txt)
        va.exact_component_weight_polys(p)


if __name__ == "__main__":
    main()
