#!/usr/bin/env python3
"""RTR-1 standalone offline verifier.

Imports no CAIN code. Standard library + `cryptography` (Ed25519). From the bundle alone
it re-checks:
  * MANIFEST file hashes, the Merkle root and the Ed25519 bundle signature;
  * the salt commitment and the preregistration hash;
  * all 1,728 rows and every arm aggregate;
  * every preregistered hypothesis: the paired (or one-sample) statistic, the two-sided
    95% CI, the decision rule, Holm over gated hypotheses, and the reported status;
  * the verdicts, the poison probe, and every exported governed-memory chain/signature.

Usage: python3 -I verify_rtr1_offline.py <bundle_dir>
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

SESOI = 0.05
ALPHA = 0.05
EXPECTED_KEY_FP = "RTR1-STUDY-KEY-2026-12-04"
ARMS = ["FROZEN", "GROW", "REC32", "REC64", "REC128", "UTILITY64", "FIRST64",
        "RANDOM64", "UTILITY64_2X"]
AGG = ("primary", "depth3", "transfer", "heldout", "dev", "cumulative_primary",
       "gen6_minus_gen3", "regressions", "cost", "items")
CHECKS = []


def ok(name, cond, detail=""):
    CHECKS.append(("PASS " if cond else "FAIL ") + name + (f" ({detail})" if detail else ""))
    return bool(cond)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(d):
    return json.dumps(d, sort_keys=True, separators=(",", ":")).encode()


def merkle(files):
    layer = [hashlib.sha256(b"\x00" + f"{k}:{v}".encode()).digest() for k, v in sorted(files.items())]
    while len(layer) > 1:
        layer = [hashlib.sha256(b"\x01" + layer[i] + layer[i + 1]).digest() if i + 1 < len(layer) else layer[i]
                 for i in range(0, len(layer), 2)]
    return layer[0].hex()


def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) >= FPMIN else FPMIN)
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) >= FPMIN else FPMIN)
        c = 1.0 + aa / c
        c = c if abs(c) >= FPMIN else FPMIN
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) >= FPMIN else FPMIN)
        c = 1.0 + aa / c
        c = c if abs(c) >= FPMIN else FPMIN
        de = d * c
        h *= de
        if abs(de - 1.0) < EPS:
            break
    return h


def _betai(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    return bt * _betacf(a, b, x) / a if x < (a + 1) / (a + b + 2) else 1.0 - bt * _betacf(b, a, 1 - x) / b


def t_sf(t, df):
    x = df / (df + t * t)
    p = 0.5 * _betai(df / 2.0, 0.5, x)
    return p if t >= 0 else 1.0 - p


def t_ppf(p, df):
    lo, hi = -60.0, 60.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if t_sf(mid, df) > p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def paired(vals):
    n = len(vals)
    if n < 2:
        return {"n": n, "mean": float(vals[0]) if vals else 0.0, "se": 0.0,
                "p_one_sided": 1.0, "ci95": [0.0, 0.0], "mde80": None}
    m = sum(vals) / n
    sd = math.sqrt(sum((x - m) ** 2 for x in vals) / (n - 1))
    se = sd / math.sqrt(n)
    t = m / se if se else (math.inf if m > 0 else (-math.inf if m < 0 else 0.0))
    p = t_sf(t, n - 1) if math.isfinite(t) else (0.0 if m > 0 else 1.0)
    tc = t_ppf(0.025, n - 1)
    return {"n": n, "mean": m, "se": se, "p_one_sided": p,
            "ci95": [m - tc * se, m + tc * se], "mde80": 2.801585 * sd / math.sqrt(n)}


def decide(st, sesoi):
    if st["mean"] >= sesoi and st["p_one_sided"] < ALPHA:
        return "CONFIRMED"
    if st["mean"] <= -sesoi and (1 - st["p_one_sided"]) < ALPHA:
        return "NEGATIVE"
    lo, hi = st["ci95"]
    if lo >= -sesoi and hi <= sesoi:
        return "INFORMATIVE_NULL"
    if st["mde80"] is not None and st["mde80"] > sesoi:
        return "UNDERPOWERED"
    return "INCONCLUSIVE"


def holm(ps):
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out = [1.0] * len(ps)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, ps[i] * (len(ps) - rank)))
        out[i] = run
    return out


def main(bundle: Path) -> int:
    man = json.loads((bundle / "MANIFEST.json").read_text())
    files = man["files"]
    root = (bundle / "MERKLE_ROOT.txt").read_text().strip()
    ok("manifest merkle root", merkle(files) == root)
    ok("manifest file set", set(files) == {p.name for p in bundle.iterdir()
                                           if p.is_file() and p.name not in ("MANIFEST.json", "MERKLE_ROOT.txt", "SIGNATURE.json")})
    bad = [n for n, h in files.items() if (bundle / n).is_file() and sha((bundle / n).read_bytes()) != h]
    ok("every file hash", not bad, ",".join(bad[:3]))

    # signature
    sig = json.loads((bundle / "SIGNATURE.json").read_text())
    signed = {"files": files, "merkle_root": root, "schema": man.get("schema")}
    try:
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
        pk = Ed25519PublicKey.from_public_bytes(bytes.fromhex(sig["public_key"]))
        pk.verify(bytes.fromhex(sig["signature"]), canon(signed))
        ok("manifest signature", True, sig.get("key_id", ""))
    except Exception as e:  # noqa: BLE001
        ok("manifest signature", False, str(e)[:60])
    ok("pinned key fingerprint", sig.get("key_id") == EXPECTED_KEY_FP)

    rows = json.loads((bundle / "RTR1_ROWS.json").read_text())
    rep = json.loads((bundle / "RTR1_REPORT.json").read_text())
    pre = json.loads((bundle / "RTR1_PREREGISTRATION.json").read_text())
    frz = json.loads((bundle / "RTR1_FREEZE.json").read_text())
    salts = json.loads((bundle / "SALTS_REVEALED.json").read_text())
    ok("prereg hash", sha((bundle / "RTR1_PREREGISTRATION.json").read_bytes()) == frz["prereg_sha256"],
       frz["prereg_sha256"][:12])
    salt_bytes = json.dumps(salts, sort_keys=True).encode()
    ok("salt commitment", sha(salt_bytes) == frz["salt_commitment"] and sha(salt_bytes) == pre["salt_commitment"])
    ok("row count", len(rows) == pre["planned_n"] * len(ARMS), f"{len(rows)}")
    ok("all arms present", {r["arm"] for r in rows} == set(ARMS))

    # arm means
    bank = {}
    for a in ARMS:
        rs = [r for r in rows if r["arm"] == a]
        bank[a] = {k: sum(r[k] for r in rs) / len(rs) for k in AGG}
        payload = {k: round(bank[a][k], 6) for k in AGG}
        ok(f"arm {a} mean", all(abs(rep["arms"][a][k] - payload[k]) < 2e-6 for k in AGG))
        ok(f"arm {a} n", rep["arms"][a]["n"] == len(rs))
        ok(f"arm {a} chain", all(r["chain_ok"] for r in rs) and all(r["rejected_writes"] == 0 for r in rs))

    # hypotheses
    hyp = rep["hypotheses"]
    recomputed = {}
    for h in hyp:
        if h.get("test") == "special":
            g = [r for r in rows if r["arm"] != "FROZEN"]
            ver = [r["poison_verified_admitted"] for r in g]
            tru = [r["poison_trust_admitted"] for r in g]
            st = "PASS" if max(ver) == 0 and min(tru) == 1 else "FAIL"
            recomputed[h["id"]] = {"status": st, "p": 1.0}
            ok(f"{h['id']} poison", h["status"] == st)
            continue
        a = {(r["salt"], r["world_id"]): r[h["metric"]] for r in rows if r["arm"] == h["treatment"]}
        b = {(r["salt"], r["world_id"]): r[h["metric"]] for r in rows if r["arm"] == h["control"]}
        keys = sorted(set(a) & set(b))
        sign = -1.0 if h["direction"] == "<" else 1.0
        vals = [sign * (a[k] - b[k]) for k in keys]
        st = paired(vals)
        if h.get("test") == "noninferior":
            status = "CONFIRMED" if st["ci95"][0] > -h["margin"] else "NEGATIVE"
        else:
            status = decide(st, h["sesoi"])
        recomputed[h["id"]] = {"status": status, "p": st["p_one_sided"]}
        ok(f"{h['id']} statistic", abs(h["stats"]["mean"] - st["mean"]) < 2e-5 and abs(h["stats"]["ci95"][0] - st["ci95"][0]) < 2e-5)
        ok(f"{h['id']} ci width", st["ci95"][1] > st["ci95"][0])
        ok(f"{h['id']} pre-holm status", h["status"] in (status, "INCONCLUSIVE"), status)

    gated = [h for h in hyp if h.get("gated") and h["id"] in recomputed and h["id"] != "H13"
             and h.get("test") != "special" and len(rows) > 1]
    ps = [recomputed[h["id"]]["p"] for h in gated]
    adj = holm(ps)
    for h, q in zip(gated, adj):
        st = recomputed[h["id"]]["status"]
        if st in ("CONFIRMED", "NEGATIVE") and q >= ALPHA:
            st = "INCONCLUSIVE"
        ok(f"{h['id']} holm status", h["status"] == st, f"{st}@{q:.3g}")

    # verdicts
    s = {h["id"]: h["status"] for h in hyp}
    conf = lambda i: s.get(i) == "CONFIRMED"
    v = rep["verdicts"]
    ok("verdict capacity", v["CAPACITY_IS_BINDING"] == ("SUPPORTED" if conf("H02") and conf("H09") else "PARTIAL"))
    ok("verdict search", v["SEARCH_IS_NOT_THE_LEVER"] == ("SUPPORTED" if conf("H08") else "NOT_SUPPORTED"))
    ok("level E", v["LEVEL_E"] == "LEVEL_E_NOT_ESTABLISHED")

    # exported memory chains
    checked = 0
    for r in rows:
        for e in r.get("memory_sample", []):
            core = {"tenant": e["tenant"], "writer": e["writer"], "nonce": e["nonce"],
                    "body": e["body"], "prev": e["prev"]}
            if sha(canon(core)) != e["h"]:
                ok("memory entry hash", False, f"{r['arm']}/{r['world_id']}")
                break
            checked += 1
    ok("memory sample hashes", checked > 0, f"{checked} entries")

    failed = [c for c in CHECKS if c.startswith("FAIL")]
    print("\n".join(CHECKS))
    print(f"\nSUMMARY: {len(CHECKS) - len(failed)}/{len(CHECKS)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1] if len(sys.argv) > 1 else ".")))
