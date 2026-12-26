#!/usr/bin/env python3
"""20/20 Hostile Negative Control Suite for BOTH verify_c22a_v1.py and verify_c22a_v2.py
executed strictly under `python -B -O -I -S`.

Every single negative control MUST:
  1. Mutate the certificate bytes (mutated != original).
  2. Exit non-zero on BOTH V1 and V2 under `-B -O -I -S`.
  3. Trigger the exact intended rejection branch in stderr on BOTH V1 and V2.
"""
import copy
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from time import monotonic_ns

BASE = Path(__file__).resolve().parent
CERT = BASE / "cert_c22a_col2026.json"
V1 = BASE / "verify_c22a_v1.py"
V2 = BASE / "verify_c22a_v2.py"


def run_verifier(script: Path, cert_path: Path):
    return subprocess.run(
        [sys.executable, "-B", "-O", "-I", "-S", str(script), "--cert", str(cert_path)],
        capture_output=True,
        text=True,
        timeout=420,
    )


def build_controls(orig_text: str, orig_obj: dict):
    controls = []

    def add_text_nc(name, mut_fn, v1_expect, v2_expect):
        mut_txt = mut_fn(orig_text)
        if mut_txt == orig_text:
            raise RuntimeError(f"{name}: text mutation produced identical text!")
        controls.append((name, mut_txt, v1_expect, v2_expect))

    def add_json_nc(name, mut_fn, v1_expect, v2_expect):
        obj = copy.deepcopy(orig_obj)
        mut_fn(obj)
        mut_txt = json.dumps(obj, indent=2) + "\n"
        if mut_txt == orig_text:
            raise RuntimeError(f"{name}: JSON mutation produced identical text!")
        controls.append((name, mut_txt, v1_expect, v2_expect))

    # NC01: Float literal in JSON
    add_text_nc(
        "NC01_json_float_token",
        lambda s: s.replace('"Ms": [\n    251,\n    50\n  ]', '"Ms": [5.02, 1]') if '"Ms": [\n' in s else s.replace("[251, 50]", "[5.02, 1]"),
        "float token forbidden",
        "float literal forbidden",
    )

    # NC02: NaN constant in JSON
    add_text_nc(
        "NC02_json_nan_constant",
        lambda s: s.replace('"s2": [\n    1,\n    2\n  ]', '"s2": [NaN, 2]') if '"s2": [\n' in s else s.replace("[1, 2]", "[NaN, 2]", 1),
        "non-finite constant forbidden",
        "constant forbidden",
    )

    # NC03: Zero denominator in rational pair
    add_json_nc(
        "NC03_zero_denominator",
        lambda d: d.__setitem__("Ms", [251, 0]),
        "positive int den",
        "positive int den",
    )

    # NC04: Wrong constant header
    add_json_nc(
        "NC04_wrong_constant_header",
        lambda d: d.__setitem__("constant", "C_99z"),
        "unexpected constant/direction",
        "constant/direction mismatch",
    )

    # NC05: Non-monotonic a1 scale ordering
    def mut_nc05(d):
        d["a1"][0], d["a1"][1] = d["a1"][1], d["a1"][0]
    add_json_nc("NC05_a1_non_monotonic", mut_nc05, "a1 strictly increasing", "a1 increasing")

    # NC06: Negative c2 weight
    def mut_nc06(d):
        d["c2"][0] = [-d["c2"][0][0], d["c2"][0][1]]
    add_json_nc("NC06_c2_negative", mut_nc06, "a2 and c2 must be strictly positive", "a2/c2 positive")

    # NC07: Negated c1[0] violating P_mon(0) > 0
    def mut_nc07(d):
        d["c1"][0] = [-d["c1"][0][0], d["c1"][0][1]]
    add_json_nc("NC07_pmon_lead_negative", mut_nc07, "c1[0]*a1[0] must be > 0", "c1[0]*a1[0] > 0")

    # NC08: Interior P_mon(u) violation (u > 0) while c1[0] > 0
    def mut_nc08(d):
        d["c1"][2] = [-1, 1]
    add_json_nc("NC08_pmon_interior_violated", mut_nc08, "P_mon failed", "P_mon failed")

    # NC09: Riesz phi_in <= 0 (c1_sub = 1)
    def mut_nc09(d):
        d["c1_sub"] = [1, 1]
        d["a"] = [55, 100]  # keep H < Ms, fail SM or phi_in! Wait: SM runs first; to hit phi_in directly, set c1_sub=1 -> tail also fails!
        # Wait: make SM pass? If c1_sub = 1, 2*pi^2*c1_sub = 2*pi^2 so SM tail always fails before Package!
        # Instead trigger phi_in via c2_sub > 0 with large s2 so SM passes or test SM high-k!
        # Wait: let's trigger phi_in directly by setting c1_sub = 94/100, c2_sub = 1/100, s2 = 100/1? No, check a^2*s2 < 2!
        # Better: c1_sub = 942/1000, c2_sub = 4/100, a = 630/1000, s2 = 4/1 -> r_in = 0.04*0.63^4*4*(4/pi)^1.5 = 0.036 -> wait
        # If c1_sub = 942/1000, c2_sub = 1/10, s2 = 4/1, a = 62/100 -> r_in = 0.1*0.62^4*4*(4/pi)^1.5 = 0.085 > 0.058 = 1-c1_sub!
        # And H + c2_sub = 8*pi*0.62*0.942/3 + 0.1 = 4.992 < 5.02!
        d["c1_sub"] = [471, 500]
        d["c2_sub"] = [1, 10]
        d["a"] = [62, 100]
        d["s2"] = [4, 1]
    add_json_nc("NC09_riesz_phi_in_violated", mut_nc09, "phi_min must be strictly positive", "phi_min positive")

    # NC10: Riesz 4-IBP tail bound violated (boost c1[6] heavily while P_mon stays > 0)
    def mut_nc10(d):
        d["c1"][6] = [5, 1]
    add_json_nc("NC10_riesz_4ibp_tail_violated", mut_nc10, "Riesz 4-IBP tail failed", "Riesz 4-IBP tail failed")

    # NC11: Sherman-Morrison h_hat(0) >= Ms
    add_json_nc(
        "NC11_sm_h0_exceeds_Ms",
        lambda d: d.__setitem__("c2_sub", [2, 1]),
        "h_hat(0) >= Ms",
        "h_hat(0) >= Ms",
    )

    # NC12: Sherman-Morrison k0 >= 9/2 domain guard
    def mut_nc12(d):
        d["Ms"] = [4, 1]
        d["a"] = [1, 2]
        d["c1_sub"] = [1, 2]
    add_json_nc("NC12_sm_k0_domain_guard", mut_nc12, "k0 must be < 9/2", "k0 must be < 9/2")

    # NC13: Sherman-Morrison low-k F/D_eff violated (alpha_th too small)
    add_json_nc(
        "NC13_sm_lowk_violated",
        lambda d: d.__setitem__("alpha_th", [1, 20]),
        "SM low-k failed",
        "SM low-k failed",
    )

    # NC14: Sherman-Morrison high-k tail violated (c1_sub = 99/100, a = 60/100 so H < Ms passes!)
    def mut_nc14(d):
        d["c1_sub"] = [99, 100]
        d["a"] = [60, 100]
    add_json_nc("NC14_sm_highk_tail_violated", mut_nc14, "SM high-k tail failed", "SM high-k tail failed")

    # NC15: Sherman-Morrison high-k interior bisection violated (c1_sub = 955/1000, a = 626/1000 so tail < 2*pi^2 passes, interior fails!)
    def mut_nc15(d):
        d["c1_sub"] = [955, 1000]
        d["a"] = [626, 1000]
    add_json_nc("NC15_sm_highk_interior_violated", mut_nc15, "SM high-k failed", "SM high-k failed")

    # NC16: R_min exceeds (3*pi)^(1/3) ~ 2.1123
    add_json_nc(
        "NC16_Rmin_exceeds_R4pi",
        lambda d: d.__setitem__("R_min", [212, 100]),
        "R_4pi must exceed R_min",
        "R_4pi > R_min",
    )

    # NC17: R_cut3 <= R_min
    add_json_nc(
        "NC17_Rcut3_le_Rmin",
        lambda d: d.__setitem__("R_cut3", [210, 100]),
        "R_cut3 must exceed R_min",
        "R_cut3 > R_min",
    )

    # NC18: Short-radius C >= 3 exclusion violated (R_cut3 = 3)
    add_json_nc(
        "NC18_short_radius_violated",
        lambda d: d.__setitem__("R_cut3", [3, 1]),
        "short-radius exclusion failed",
        "short-radius exclusion failed",
    )

    # NC19: C = 2 Hopf-link bound violated (target = 8)
    add_json_nc(
        "NC19_hopf_link_C2_violated",
        lambda d: d.__setitem__("target_rational", [8, 1]),
        "Hopf-link check failed",
        "Hopf-link check failed",
    )

    # NC20: Target inflated above certified ceiling (6.140 > 6.1384)
    add_json_nc(
        "NC20_target_above_ceiling",
        lambda d: d.__setitem__("target_rational", [307, 50]),
        "Uniform y-bisection failed",
        "Uniform y-bisection failed",
    )

    return controls


def main():
    t0 = monotonic_ns()
    orig_text = CERT.read_text(encoding="utf-8")
    orig_obj = json.loads(orig_text)
    controls = build_controls(orig_text, orig_obj)
    if len(controls) != 20:
        raise RuntimeError(f"Expected 20 negative controls, got {len(controls)}")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        tasks = []
        for idx, (name, mut_txt, v1_exp, v2_exp) in enumerate(controls, 1):
            cpath = tmp_dir / f"{name}.json"
            cpath.write_text(mut_txt, encoding="utf-8", newline="\n")
            tasks.append((idx, name, "V1", V1, cpath, v1_exp))
            tasks.append((idx, name, "V2", V2, cpath, v2_exp))

        def run_task(t):
            idx, name, tag, script, cpath, exp = t
            r = run_verifier(script, cpath)
            if r.returncode == 0:
                raise RuntimeError(f"{name}: {tag} FAILED TO REJECT!")
            if exp not in r.stderr:
                raise RuntimeError(f"{name}: {tag} wrong error branch! Expected '{exp}', got:\n{r.stderr}")
            return idx, name, tag, exp

        done_by_nc = {}
        with ThreadPoolExecutor(max_workers=16) as ex:
            futs = [ex.submit(run_task, t) for t in tasks]
            for fut in as_completed(futs):
                idx, name, tag, exp = fut.result()
                done_by_nc.setdefault(idx, {})[tag] = exp
                if len(done_by_nc[idx]) == 2:
                    print(
                        f"  [{idx:02d}/20] {name}: V1 REJECTED ('{done_by_nc[idx]['V1']}') & "
                        f"V2 REJECTED ('{done_by_nc[idx]['V2']}')",
                        flush=True,
                    )
        if len(done_by_nc) != 20:
            raise RuntimeError(f"Expected 20 completed controls, got {len(done_by_nc)}")

    sec = (monotonic_ns() - t0) // 1000000
    print(f"\nALL 20/20 NEGATIVE CONTROLS REJECTED ON EXACT INTENDED BRANCHES BY BOTH V1 AND V2 ({sec // 1000}.{sec % 1000:03d}s)!", flush=True)


if __name__ == "__main__":
    main()
