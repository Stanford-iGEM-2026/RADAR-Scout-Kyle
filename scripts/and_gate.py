"""AND-gate combination analysis for RADAR sensors.

A single-input sensor fires wherever its trigger is present. Two triggers wired
as an AND gate fire only where BOTH are present, which can buy specificity — but
only if the two genes are not simply co-expressed. If A and B mark the same cells,
requiring both costs coverage and buys nothing.

That is exactly what cannot be computed from the scored tables. They hold
marginal detection rates only, and combining those requires assuming
P(A and B) = P(A) x P(B). Fibrosis programme genes are strongly co-regulated, so
that assumption inflates the apparent specificity gain of every pair. This script
therefore works from per-cell detection matrices (``*_codetect.parquet``, written
by ``modal_app/census_pull.py::codetect_h5ad``) and counts real co-detection.

The independence prediction is reported alongside the observed value, so the size
of that error is visible rather than assumed away.

Everything is donor-aware: rates are computed within each donor, then averaged
across donors, so one deeply-sampled patient cannot carry a combination.
"""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from jsonio import write_json

OUT = Path("outputs")
DASH = Path("dashboard/public/data")

# Off-target populations, in the order a sensor designer cares about.
OFF = {"H": "Healthy, same cell type", "B": "Bystander cell types"}
MIN_CELLS_PER_DONOR = 10   # a donor contributing fewer cells cannot estimate a rate
MAX_PAIRS_FOR_TRIPLES = 40  # only extend the best pairs — triples are O(n^3)


def _donor_rate(mask: np.ndarray, donor: np.ndarray) -> tuple[float, int]:
    """Mean over donors of the within-donor ON rate, plus the donor count.

    Pooling cells directly would let one patient with thousands of cells decide
    the answer for the cohort — the same pseudoreplication the scorer avoids.
    """
    df = pd.DataFrame({"on": mask.astype(float), "d": donor})
    g = df.groupby("d")["on"]
    keep = g.count() >= MIN_CELLS_PER_DONOR
    per = g.mean()[keep]
    if not len(per):
        return float("nan"), 0
    return float(per.mean()), int(len(per))


def analyse(cohort: str, top_k: int = 20, min_coverage: float = 0.15) -> dict | None:
    p = OUT / f"{cohort}_codetect.parquet"
    if not p.exists():
        print(f"  [skip {cohort}] no codetect parquet")
        return None
    cd = pd.read_parquet(p)
    genes = [c for c in cd.columns if c not in ("pop", "donor")][:top_k]
    pops = {q: cd[cd["pop"] == q] for q in cd["pop"].unique()}
    if "P" not in pops:
        print(f"  [skip {cohort}] no pathogenic cells")
        return None
    offs = [q for q in ("H", "B") if q in pops and len(pops[q])]

    def rates(mask_fn):
        """ON rate in every population for a boolean rule over the gene columns."""
        out = {}
        for q, sub in pops.items():
            if q != "P" and q not in offs:
                continue
            r, nd = _donor_rate(mask_fn(sub), sub["donor"].to_numpy())
            out[q] = {"rate": r, "n_donors": nd}
        return out

    # ---- singles: the baseline every combination has to beat --------------
    singles = {}
    for g in genes:
        r = rates(lambda s, g=g: s[g].to_numpy() > 0)
        onP = r["P"]["rate"]
        leak = max((r[q]["rate"] for q in offs if q in r), default=float("nan"))
        singles[g] = {
            "gene": g, "onP": onP, "leak": leak,
            "per_pop": {q: round(r[q]["rate"], 4) for q in r},
            "J": onP - leak,
            "sel": onP / max(leak, 1e-6),
        }

    # ---- pairs ------------------------------------------------------------
    pairs = []
    for a, b in itertools.combinations(genes, 2):
        r = rates(lambda s, a=a, b=b: (s[a].to_numpy() > 0) & (s[b].to_numpy() > 0))
        onP = r["P"]["rate"]
        if not np.isfinite(onP) or onP < min_coverage:
            continue  # a gate that fires in too few target cells is not a sensor
        leak = max((r[q]["rate"] for q in offs if q in r), default=float("nan"))
        worst_pop = max(((r[q]["rate"], q) for q in offs if q in r), default=(0, "—"))[1]
        J = onP - leak
        bestSingle = max(singles[a]["J"], singles[b]["J"])
        # What independence WOULD have predicted, for comparison.
        indepP = singles[a]["per_pop"].get("P", 0) * singles[b]["per_pop"].get("P", 0)
        pairs.append({
            "genes": [a, b], "onP": round(onP, 4), "leak": round(leak, 4),
            "J": round(J, 4), "sel": round(onP / max(leak, 1e-6), 2),
            "worst_pop": OFF.get(worst_pop, worst_pop),
            "per_pop": {q: round(r[q]["rate"], 4) for q in r},
            "n_donors": {q: r[q]["n_donors"] for q in r},
            "bestSingleJ": round(bestSingle, 4),
            "dJ": round(J - bestSingle, 4),
            "indep_onP": round(indepP, 4),
            # >1 means the genes co-occur more than chance, i.e. they mark the
            # same cells and the AND gate buys less than independence implies.
            "codep": round(onP / max(indepP, 1e-6), 2),
        })
    pairs.sort(key=lambda x: -x["J"])

    # Youden J and selectivity rank combinations differently, and neither is
    # "the" right answer. J maximises (true positives - false positives), which
    # favours coverage; selectivity maximises the on-target:off-target RATIO,
    # which is what bounds toxicity. AND-gating almost always trades the first
    # for the second, so both orderings are kept and the panel shows both.
    by_sel = sorted([x for x in pairs if x["onP"] >= min_coverage],
                    key=lambda x: -x["sel"])

    # ---- triples, built only on the strongest pairs -----------------------
    triples = []
    for base in pairs[:MAX_PAIRS_FOR_TRIPLES]:
        a, b = base["genes"]
        for c in genes:
            if c in (a, b):
                continue
            key = tuple(sorted([a, b, c]))
            if any(tuple(sorted(t["genes"])) == key for t in triples):
                continue
            r = rates(lambda s, a=a, b=b, c=c: (s[a].to_numpy() > 0) & (s[b].to_numpy() > 0) & (s[c].to_numpy() > 0))
            onP = r["P"]["rate"]
            if not np.isfinite(onP) or onP < min_coverage:
                continue
            leak = max((r[q]["rate"] for q in offs if q in r), default=float("nan"))
            J = onP - leak
            triples.append({
                "genes": list(key), "onP": round(onP, 4), "leak": round(leak, 4),
                "J": round(J, 4), "sel": round(onP / max(leak, 1e-6), 2),
                "per_pop": {q: round(r[q]["rate"], 4) for q in r},
                "dJ": round(J - base["J"], 4),
            })
    triples.sort(key=lambda x: -x["J"])

    best_single_J = max((s["J"] for s in singles.values() if np.isfinite(s["J"])), default=0)
    best_single_sel = max((s["sel"] for s in singles.values() if np.isfinite(s["sel"])), default=0)
    # Tie the cohort to the disease tab it belongs to, so the portal can find it.
    disease = ""
    mp = OUT / f"{cohort}_meta.json"
    if mp.exists():
        disease = str(json.load(open(mp)).get("disease") or "")

    return {
        "cohort": cohort,
        "disease": disease,
        "disease_key": (disease.replace(" ", "_") + "_pooled") if disease else "",
        "n_cells": {q: int(len(s)) for q, s in pops.items()},
        "n_donors": {q: int(s["donor"].nunique()) for q, s in pops.items()},
        "min_coverage": min_coverage,
        "singles": sorted(
            [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}
             for s in singles.values()],
            key=lambda x: -x["J"] if np.isfinite(x["J"]) else 0),
        "pairs": pairs[:60],
        "pairs_by_sel": by_sel[:60],
        "triples": triples[:30],
        "best_single_J": round(best_single_J, 4),
        "best_single_sel": round(best_single_sel, 2),
        "best_pair_sel": by_sel[0]["sel"] if by_sel else None,
        "best_pair_J": pairs[0]["J"] if pairs else None,
        "best_triple_J": triples[0]["J"] if triples else None,
    }


def main(cohorts: list[str] | None = None):
    if not cohorts:
        cohorts = sorted(p.name.replace("_codetect.parquet", "")
                         for p in OUT.glob("*_codetect.parquet"))
    payload = {}
    for c in cohorts:
        res = analyse(c)
        if not res:
            continue
        payload[c] = res
        print(f"\n=== {c} — cells {res['n_cells']} donors {res['n_donors']} ===")
        print(f"  best single J = {res['best_single_J']}  "
              f"best pair J = {res['best_pair_J']}  best triple J = {res['best_triple_J']}")
        print(f"\n  {'combination':30s} {'onP':>7s} {'leak':>7s} {'J':>7s} {'sel':>6s} "
              f"{'dJ vs best single':>18s} {'codep':>6s}")
        for x in res["pairs"][:10]:
            print(f"  {'+'.join(x['genes']):30s} {x['onP']:7.3f} {x['leak']:7.3f} "
                  f"{x['J']:7.3f} {x['sel']:6.1f} {x['dJ']:+18.3f} {x['codep']:6.2f}")
        print(f"\n  best by SELECTIVITY (on-target : worst off-target ratio):")
        for x in res["pairs_by_sel"][:6]:
            print(f"  {'+'.join(x['genes']):30s} {x['onP']:7.3f} {x['leak']:7.3f} "
                  f"{x['J']:7.3f} {x['sel']:6.1f}")
        print(f"    best single selectivity = {res['best_single_sel']}")
        print(f"\n  top singles:")
        for s in res["singles"][:5]:
            print(f"  {s['gene']:30s} {s['onP']:7.3f} {s['leak']:7.3f} {s['J']:7.3f} {s['sel']:6.1f}")
        if res["triples"]:
            print(f"\n  top triples:")
            for x in res["triples"][:5]:
                print(f"  {'+'.join(x['genes']):30s} {x['onP']:7.3f} {x['leak']:7.3f} "
                      f"{x['J']:7.3f} {x['sel']:6.1f} {x['dJ']:+18.3f}")

    if payload:
        DASH.mkdir(parents=True, exist_ok=True)
        write_json(payload, DASH / "and_gate.json")
        print(f"\nwrote {DASH/'and_gate.json'} ({len(payload)} cohorts)")


if __name__ == "__main__":
    main(sys.argv[1:] or None)
