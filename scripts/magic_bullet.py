"""Cross-organ convergence: is there a pan-fibrotic target?

Every organ fibrosis in this portal is scored independently, against its own
healthy and bystander populations. That independence is what makes an
intersection meaningful: a gene that surfaces in the top of five separately
scored organs was not put there by a shared pipeline artefact.

The output feeds the portal's "Magic Bullet" view. Two things are computed:

  1. Set structure — which organs each candidate appears in, and how the
     candidate pool partitions by the number of organs shared (the readable
     substitute for a 5-way Venn, which has 31 unreadable regions).

  2. A weakest-link ranking. A universal sensor is limited by the organ it
     performs WORST in, so candidates are ranked on the minimum across organs,
     not the mean. Ranking on the mean would let a gene that is spectacular in
     keloid and absent in kidney outrank one that is solidly good in all five —
     the opposite of what "universal" means.
"""

from __future__ import annotations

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

# How deep into each organ's ranking counts as "a target for this organ".
# 300 of ~12,000 scored genes is the top ~2.5%: generous enough that a genuinely
# convergent gene is not excluded by one organ's noise, strict enough that the
# intersection is not just "genes expressed in fibroblasts".
TOP_N = 300

# Mechanistic grouping for the shared hits. These are literature assignments,
# applied only for display — nothing in the ranking depends on them.
THEMES = [
    ("Fibrillar collagen & crosslinking", [
        "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL5A2", "COL5A3", "COL6A1", "COL6A2",
        "COL6A3", "COL8A1", "COL10A1", "COL11A1", "COL12A1", "COL14A1", "COL15A1",
        "LOX", "LOXL1", "LOXL2", "LOXL3", "PLOD1", "PLOD2", "P4HA1", "P4HA2", "P4HB",
        "SERPINH1",
    ]),
    ("Matricellular & ECM glycoprotein", [
        "POSTN", "FN1", "TNC", "THBS1", "THBS2", "THBS4", "SPARC", "SPP1", "FBN1",
        "FBLN1", "FBLN2", "FBLN5", "EMILIN1", "MFAP2", "MFAP4", "MFAP5", "LTBP1",
        "LTBP2", "VCAN", "BGN", "DCN", "LUM", "FMOD", "ASPN", "OGN", "PRELP", "COMP",
        "CTHRC1", "SFRP2", "SFRP4", "WISP1", "CCN2", "CTGF", "CYR61", "CCN1",
    ]),
    ("Myofibroblast contractile programme", [
        "ACTA2", "TAGLN", "CNN1", "MYL9", "MYH10", "TPM1", "TPM2", "PALLD", "LMOD1",
        "CALD1", "FLNA", "TLN1", "VCL", "ZYX", "ACTN1", "ACTB", "CDH11",
    ]),
    ("TGF-beta / WNT signalling", [
        "TGFB1", "TGFB2", "TGFB3", "TGFBI", "TGFBR1", "TGFBR2", "SMAD3", "SMAD7",
        "SKIL", "SERPINE1", "PMEPA1", "LTBP1", "WNT5A", "WNT2", "FZD1", "SFRP2",
        "SFRP4", "DKK3", "NOTCH3", "JAG1", "HEY1", "HES1",
    ]),
    ("Matrix turnover & protease control", [
        "MMP1", "MMP2", "MMP3", "MMP9", "MMP11", "MMP13", "MMP14", "MMP19", "MMP23B",
        "TIMP1", "TIMP2", "TIMP3", "ADAM12", "ADAM19", "ADAMTS1", "ADAMTS2",
        "ADAMTS4", "ADAMTS12", "ADAMTS14", "CTSK", "PLAU", "PLAUR", "SERPINE2",
    ]),
    ("Adhesion, migration & surface receptor", [
        "ITGA11", "ITGB1", "ITGA5", "ITGAV", "ITGB5", "THY1", "PDGFRA", "PDGFRB",
        "FAP", "DDR2", "CD248", "ENG", "NT5E", "LRRC15", "MEDAG", "PDPN",
    ]),
    ("Growth factor & secreted mediator", [
        "IGFBP3", "IGFBP4", "IGFBP5", "IGFBP6", "IGFBP7", "CXCL12", "CXCL14", "PDGFC",
        "HGF", "VEGFA", "CTHRC1", "GREM1", "INHBA", "BMP1", "FGF7", "FGF10",
    ]),
]
_THEME_OF = {g: name for name, gs in THEMES for g in gs}


def _pooled_full() -> dict:
    """Rebuild each organ's COMPLETE pooled ranking, not the portal's top-600.

    The dashboard JSON is truncated for payload size, so a gene ranked 900th in
    one organ would be indistinguishable from one that is not expressed there at
    all. Quantifying a near-miss is the whole point of this view, so we re-pool
    from the parquet tables via the same function the portal build uses.
    """
    import build_dashboard_data as B  # same directory

    manifest = json.load(open(B.OUT / "manifest.json"))
    groups: dict = {}
    for d in manifest["diseases"]:
        if d["out_name"] in B_EXCLUDE:
            continue
        groups.setdefault(d["disease"], []).append(d["out_name"])
    for name, dis, _ct, _c in [("keloid_geo", "keloid", None, None),
                               ("keloid_deng_mfb", "keloid", None, None)]:
        if (B.OUT / f"{name}_racs.parquet").exists() and name not in groups.get(dis, []):
            groups.setdefault(dis, []).append(name)

    out = {}
    for dis, keys in groups.items():
        pooled = B.pool_cohorts(keys)
        if pooled is not None and len(pooled):
            out[dis.replace(" ", "_") + "_pooled"] = pooled
    return out


# Mirrors the exclusions in build_dashboard_data.main().
B_EXCLUDE = {"keloid_v2", "melanoma_malignant", "melanoma_7b20c613", "melanoma_b617ee1b",
             "heart_chaffin", "heart_periheart", "heart_carebank", "lung_ild",
             "liver_cholangitis", "liver_cholangitis_sc", "skin_scleroderma",
             "keloid_skinfibro", "ssc_ild_valenzi", "lung_reyfman"}


def _rank_metric(df: pd.DataFrame) -> str:
    for m in ("RCS", "spec_score", "DSS"):
        if m in df.columns and df[m].notna().any():
            return m
    return "pooled_score"


def build():
    organs, full = {}, {}
    for key, df in sorted(_pooled_full().items()):
        m = _rank_metric(df)
        d = df[df[m].notna()].copy()
        # A target must be UP in disease. Without this a gene that is strongly
        # down-regulated everywhere would look just as "convergent" as one that
        # is up — same consistency, opposite biology, and useless as a sensor.
        if "log2FC" in d.columns:
            d = d[d["log2FC"] > 0]
        d = d.sort_values(m, ascending=False).drop_duplicates("gene").reset_index(drop=True)
        d["_rank"] = np.arange(1, len(d) + 1)
        d["_pct"] = 100.0 * (1.0 - (d["_rank"] - 1) / max(len(d), 1))
        full[key] = d.set_index("gene")
        organs[key] = full[key].head(TOP_N)
        print(f"  {key:34s} metric={m:10s} top{TOP_N} of {len(d)} up-regulated")

    if len(organs) < 2:
        print("need >= 2 organs; nothing to intersect")
        return

    names = sorted(organs)
    label = {k: k.replace("_pooled", "").replace("_", " ") for k in names}

    # ---- per-gene organ membership ----
    genes = sorted(set().union(*[set(t.index) for t in organs.values()]))
    rows = []
    for g in genes:
        present = [k for k in names if g in organs[k].index]
        # Also record where the gene sits in the organs that did NOT shortlist it.
        # "Absent" at rank 312 of 12,000 and absent at rank 9,400 are completely
        # different claims, and a binary Venn cannot tell them apart.
        per = {}
        for k in names:
            if g not in full[k].index:
                per[k] = {"pct": None, "rank": None, "inside": False, "log2FC": None,
                          "tpm_P": None, "dd": None, "sensor": None, "off": None}
                continue
            r = full[k].loc[g]
            per[k] = {
                "rank": int(r["_rank"]), "inside": g in organs[k].index,
                "pct": round(float(r["_pct"]), 1),
                "log2FC": None if pd.isna(r.get("log2FC")) else round(float(r["log2FC"]), 2),
                "tpm_P": None if pd.isna(r.get("tpm_P")) else round(float(r["tpm_P"]), 1),
                "dd": None if pd.isna(r.get("delta_detect")) else round(float(r["delta_detect"]), 1),
                "sensor": None if pd.isna(r.get("spec_score")) else round(float(r["spec_score"]), 3),
                "off": (round(float(r["tpm_P"]) / max(float(r["tpm_H"]), 1e-9), 2)
                        if pd.notna(r.get("tpm_P")) and pd.notna(r.get("tpm_H")) and float(r["tpm_H"]) > 0
                        else None),
            }

        def _min(field):
            vals = [per[k][field] for k in present if per[k][field] is not None]
            return min(vals) if vals else None

        def _mean(field):
            vals = [per[k][field] for k in present if per[k][field] is not None]
            return float(np.mean(vals)) if vals else None

        # Worst rank across ALL organs — the honest ceiling on universality.
        _ranks = [per[k]["rank"] for k in names if per[k]["rank"] is not None]
        worst_rank = max(_ranks) if len(_ranks) == len(names) else None

        rows.append({
            "gene": g,
            "n_organs": len(present),
            "organs": [label[k] for k in present],
            "per_organ": {label[k]: per[k] for k in names},
            "theme": _THEME_OF.get(g),
            # Weakest link across the organs the gene appears in.
            "min_log2FC": _min("log2FC"),
            "min_tpm": _min("tpm_P"),
            "min_dd": _min("dd"),
            "min_off": _min("off"),
            "mean_pct": None if _mean("pct") is None else round(_mean("pct"), 1),
            "worst_rank": worst_rank,
            "measured_in": int(len(_ranks)),
        })

    df = pd.DataFrame(rows)

    # ---- universality score -------------------------------------------------
    # Breadth x weakest-link strength. Breadth alone would crown any broadly
    # expressed ECM gene; weakest-link alone would crown a single-organ
    # specialist. A universal target has to clear both.
    n_org = len(names)
    breadth = df["n_organs"] / n_org
    def _n(col):
        v = df[col].astype(float)
        hi = v.quantile(0.95)
        return (v / hi).clip(0, 1).fillna(0.0) if hi and hi > 0 else v.fillna(0.0) * 0
    strength = (_n("min_log2FC") + _n("min_dd")) / 2.0
    df["universality"] = (breadth * strength).round(4)
    df = df.sort_values(["n_organs", "universality"], ascending=[False, False])

    # ---- set-size structure (the readable stand-in for a 5-way Venn) --------
    by_k = [{"k": int(k), "n_genes": int(v)}
            for k, v in df["n_organs"].value_counts().sort_index(ascending=False).items()]

    # pairwise Jaccard — how much any two organs actually share
    pair = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            sa, sb = set(organs[a].index), set(organs[b].index)
            inter = len(sa & sb)
            pair.append({"a": label[a], "b": label[b], "shared": inter,
                         "jaccard": round(inter / len(sa | sb), 3)})
    pair.sort(key=lambda x: -x["jaccard"])

    # ---- exact intersections, for an UpSet plot ---------------------------
    # A true 5-set Venn has 31 regions and is unreadable; UpSet shows the same
    # information as a sorted bar chart plus a membership dot-matrix.
    combos = []
    for key, grp in df[df["n_organs"] >= 2].groupby(df["organs"].map(tuple)):
        g2 = grp.sort_values("universality", ascending=False)
        combos.append({"organs": list(key), "k": len(key), "n_genes": int(len(grp)),
                       "genes": g2["gene"].head(12).tolist()})
    combos.sort(key=lambda c: (-c["k"], -c["n_genes"]))

    core = df[df["n_organs"] == n_org]
    theme_counts = (core["theme"].fillna("Unassigned").value_counts().to_dict()
                    if len(core) else {})

    payload = {
        "organs": [label[k] for k in names],
        "n_organs": n_org,
        "top_n": TOP_N,
        "by_k": by_k,
        "pairwise": pair,
        "combos": combos,
        "themes": theme_counts,
        "genes": json.loads(df[df["n_organs"] >= 2].head(260).to_json(orient="records")),
    }
    DASH.mkdir(parents=True, exist_ok=True)
    write_json(payload, DASH / "magic_bullet.json")

    print(f"\n  organs: {', '.join(label[k] for k in names)}")
    print(f"  shared-by-k: {by_k}")
    print(f"  core (all {n_org}): {len(core)} genes")
    if len(core):
        cols = ["gene", "n_organs", "min_log2FC", "min_dd", "min_tpm", "universality", "theme"]
        print(core[cols].head(25).to_string(index=False))
    print(f"\n  themes in core: {theme_counts}")
    print(f"  top pairwise: {pair[:3]}")


if __name__ == "__main__":
    build()
