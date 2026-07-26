#!/usr/bin/env python3
"""
NMA data preparation: extract arm-level binary outcome data from nma_primary JSONs
and build a study-level dataset for R netmeta/gemtc.

Usage: python3 nma_prep.py [--tier composite|grv|diarrhea|all]

Treatment nodes (5 feeding strategies):
  A: gastric_continuous (reference)
  B: gastric_intermittent
  C: gastric_bolus
  D: postpyloric_continuous
  E: postpyloric_intermittent
"""

import json, os, re, sys
import pandas as pd
import numpy as np
from collections import Counter

BASE = os.path.dirname(os.path.abspath(__file__))
JSON_DIR = os.path.join(BASE, "qianwen_batch")

# Parse args
TIER_FILTER = "all"
if "--tier" in sys.argv:
    idx = sys.argv.index("--tier")
    TIER_FILTER = sys.argv[idx + 1]
    print(f"Tier filter: {TIER_FILTER}")

OUTPUT = os.path.join(BASE, f"nma_data{'_'+TIER_FILTER if TIER_FILTER != 'all' else ''}.csv")
OUTPUT_SYMPTOM = os.path.join(BASE, "nma_data_symptoms.csv")
REPORT = os.path.join(BASE, "nma_data_report.txt")

# ---- Treatment node mapping ----
NODE_MAP = {
    "gastric_continuous": "gastric_continuous",
    "gastric_intermittent": "gastric_intermittent",
    "gastric_bolus": "gastric_bolus",
    "postpyloric_continuous": "postpyloric_continuous",
    "postpyloric_intermittent": "postpyloric_intermittent",
}
EXCLUDED_CATS = {"other", "prokinetic_agent", "prokinetic", "probiotic", "synbiotic",
                 "formula", "placebo", "standard_care", "grv_monitor", "grv_no_monitor",
                 "grv_return", "grv_discard", "mixed_timing", "early_en", "delayed_en",
                 "standard_en"}
NODE_LABELS = ["gastric_continuous", "gastric_intermittent", "gastric_bolus",
               "postpyloric_continuous", "postpyloric_intermittent"]

report = []
def rprint(s):
    print(s)
    report.append(s)

# ---- Load papers ----
rprint("Loading nma_primary papers...")
papers = []
for fname in sorted(os.listdir(JSON_DIR)):
    if not fname.startswith("DEDUP_") or not fname.endswith(".json"):
        continue
    path = os.path.join(JSON_DIR, fname)
    with open(path) as f:
        data = json.load(f)
    if data.get("status") != "ok":
        continue
    papers.append(data)

rprint(f"Total JSONs: {len(papers)}")

# ---- Filter to nma_primary ----
import pandas as pd
meta = pd.read_csv(os.path.join(BASE, "fulltext_screened_v3.csv"))
nma_ids = set(meta[meta["analysis_module"] == "nma_primary"]["dedup_id"])
nma_papers = [p for p in papers if p["dedup_id"] in nma_ids]
rprint(f"nma_primary papers: {len(nma_papers)}")

# ---- Extract study-level data ----
studies = []
excluded_studies = []
symptom_data = []  # per-symptom data for sensitivity analysis
symptom_counter = Counter()

for paper in nma_papers:
    did = paper["dedup_id"]
    ext = paper.get("extracted", {})

    # Population
    pop = ext.get("population", {}) or {}
    arms = pop.get("arms") or []
    n_rand = pop.get("n_randomized")

    # Intervention
    interv = ext.get("intervention", {}) or {}
    iarms = interv.get("arms") or []

    # Outcomes
    fio = ext.get("fi_outcomes", {}) or {}
    items = fio.get("items") or []

    # ---- Map arms to treatment nodes ----
    arm_data = []  # list of {label, n, category, node}
    for i, ia in enumerate(iarms):
        cat = ia.get("category", "other")
        node = NODE_MAP.get(cat)
        if node is None:
            # Not a feeding strategy node
            if cat not in EXCLUDED_CATS:
                rprint(f"  WARNING {did}: unknown category '{cat}'")
            continue
        # Get arm n from population data
        n = None
        label = ia.get("label", "")
        if i < len(arms):
            n = arms[i].get("n")
        arm_data.append({"label": label, "n": n, "category": cat, "node": node})

    if len(arm_data) < 2:
        excluded_studies.append(f"{did}: <2 valid feeding strategy arms (has {len(arm_data)})")
        continue

    # ---- Outcome tiering (ChatGPT-corrected approach) ----
    # Classify each outcome item into a tier
    COMPOSITE_KW = [
        "feeding intolerance", "enteral feeding intolerance", "feed intolerance",
        "intolerance of enteral", "enteral nutrition intolerance",
        "喂养不耐受", "肠内营养不耐受", "不耐受", "总并发症",
        "总发生率", "总不良", "胃肠道并发症", "消化道并发症",
        "gi complications", "gastrointestinal complications",
        "feeding tolerance", "tolerance rate", "耐受率", "耐受性",
        "upper digestive intolerance", "udi",
    ]
    GRV_KW = ["胃潴留", "grv", "gastric residual", "high gastric",
              "increased gastric", "gastric retention", "胃残留",
              "胃残余", "residual gastric", "residual volume"]
    DIARRHEA_KW = ["腹泻", "diarrhea", "diarrhoea"]

    def classify_item(symptom):
        s = (symptom or "").strip().lower()
        for kw in COMPOSITE_KW:
            if kw.lower() in s:
                return "composite"
        for kw in GRV_KW:
            if kw.lower() in s:
                return "grv"
        for kw in DIARRHEA_KW:
            if kw.lower() in s:
                return "diarrhea"
        return "other"

    # Group items by tier
    tier_items = {"composite": [], "grv": [], "diarrhea": []}
    for it in items:
        tier = classify_item(it.get("symptom"))
        if tier in tier_items:
            tier_items[tier].append(it)

    # ---- Map outcomes to arms ----
    if len(items) == 0:
        excluded_studies.append(f"{did}: no outcome data")
        continue

    # Build arm name -> node mapping (same logic as before)
    outcome_arm_names = list(set(it.get("arm", "") for it in items if it.get("arm")))
    arm_name_to_node = {}

    for oan in outcome_arm_names:
        matched = None
        for ad in arm_data:
            if oan == ad["label"]:
                matched = ad["node"]; break
        if matched is None:
            for ad in arm_data:
                if oan in ad["label"] or ad["label"] in oan:
                    matched = ad["node"]; break
        if matched is None:
            keywords_map = [
                (["观察组","观察","试验组","实验组","干预组","治疗组","研究组",
                  "observation","intervention","experimental","treatment",
                  "probiotic","synbiotic","EN组","早期","空肠","鼻肠",
                  "幽门后","经鼻空肠","鼻空肠管","螺旋管","间断","intermittent",
                  "bolus","团注","分次","含益生菌"], 0),
                (["对照组","对照","常规","传统","标准","安慰剂",
                  "control","standard","conventional","placebo",
                  "胃管","鼻胃","nasogastric","gastric","continuous",
                  "持续","泵入","常规EN"], 1),
            ]
            for keywords, default_idx in keywords_map:
                if any(kw in oan for kw in keywords):
                    if default_idx < len(arm_data):
                        matched = arm_data[default_idx]["node"]; break
        if matched is None and len(arm_data) == 2:
            already_matched = set(arm_name_to_node.values())
            if len(already_matched) == 1:
                for ad in arm_data:
                    if ad["node"] not in already_matched:
                        matched = ad["node"]; break
        if matched:
            arm_name_to_node[oan] = matched

    # ---- Select best tier and aggregate ----
    # Priority: composite > grv > diarrhea
    def aggregate_tier(tier_name, items_list):
        """Aggregate events per node for a given tier."""
        outcomes = {}
        for it in items_list:
            arm_name = it.get("arm", "")
            n_events = it.get("n_events")
            n_analyzed = it.get("n_analyzed")
            if n_events is None or n_analyzed is None:
                continue
            node = arm_name_to_node.get(arm_name)
            if node is None:
                continue
            if node not in outcomes:
                outcomes[node] = {"events": 0, "n_analyzed": 0}
            try:
                # Cap events at n_analyzed (shouldn't exceed for single symptom)
                e = min(int(n_events), int(n_analyzed))
                outcomes[node]["events"] = max(outcomes[node]["events"], e)
                outcomes[node]["n_analyzed"] = int(n_analyzed)
            except (ValueError, TypeError):
                pass
        return outcomes

    chosen_tier = None
    arm_outcomes = None
    tiers_to_try = [TIER_FILTER] if TIER_FILTER != "all" else ["composite", "grv", "diarrhea"]
    for tier in tiers_to_try:
        if tier_items[tier]:
            ao = aggregate_tier(tier, tier_items[tier])
            # Need at least 2 arms with data
            if len(ao) >= 2:
                arm_outcomes = ao
                chosen_tier = tier
                break

    if arm_outcomes is None:
        excluded_studies.append(f"{did}: no valid outcome tier")
        continue

    # Track symptoms for sensitivity (record the chosen tier)
    for it in items:
        symptom = it.get("symptom", "")
        if symptom:
            symptom_counter[symptom] += 1
            n_events = it.get("n_events")
            n_analyzed = it.get("n_analyzed")
            arm_name = it.get("arm", "")
            node = arm_name_to_node.get(arm_name)
            symptom_data.append({
                "dedup_id": did,
                "symptom": symptom,
                "arm": node,
                "arm_label": arm_name,
                "n_events": n_events,
                "n_analyzed": n_analyzed,
                "outcome_tier": chosen_tier,
            })

    # ---- Build study row ----
    # Only include arms that have outcome data AND are valid nodes
    valid_nodes = []
    for ad in arm_data:
        node = ad["node"]
        if node in arm_outcomes:
            ao = arm_outcomes[node]
            if ao["n_analyzed"] > 0:
                valid_nodes.append({
                    "node": node,
                    "label": ad["label"],
                    "events": ao["events"],
                    "n": ao["n_analyzed"],
                })

    # Deduplicate: if same node appears twice in a 3-arm trial, merge them
    node_counts = {}
    for vn in valid_nodes:
        n = vn["node"]
        if n not in node_counts:
            node_counts[n] = []
        node_counts[n].append(vn)

    merged = []
    for node, entries in node_counts.items():
        if len(entries) > 1:
            total_events = sum(e["events"] for e in entries)
            total_n = sum(e["n"] for e in entries)
            merged.append({"node": node, "label": " + ".join(e["label"] for e in entries),
                          "events": total_events, "n": total_n})
        else:
            merged.append(entries[0])

    valid_nodes = merged

    if len(valid_nodes) < 2:
        excluded_studies.append(f"{did}: <2 arms after outcome mapping (has {len(valid_nodes)})")
        continue

    # Sort nodes by label for consistency
    valid_nodes.sort(key=lambda x: x["node"])

    # Build study row
    study = {
        "studlab": did,
        "n_arms": len(valid_nodes),
        "n_randomized": n_rand,
    }
    for i, vn in enumerate(valid_nodes):
        j = i + 1
        study[f"treat{j}"] = vn["node"]
        study[f"event{j}"] = vn["events"]
        study[f"n{j}"] = vn["n"]

    studies.append(study)

rprint(f"\nStudies for NMA: {len(studies)}")
rprint(f"Excluded: {len(excluded_studies)}")
for es in excluded_studies:
    rprint(f"  {es}")

# ---- Save NMA dataset ----
df = pd.DataFrame(studies)
# Fill missing columns for 2-arm studies
for col in ["treat3", "event3", "n3"]:
    if col not in df.columns:
        df[col] = np.nan

# Add arm counts
rprint(f"\nTreatment node frequencies:")
for node in NODE_LABELS:
    count_t1 = (df["treat1"] == node).sum()
    count_t2 = (df["treat2"] == node).sum()
    count_t3 = (df.get("treat3", pd.Series()).eq(node).sum() if "treat3" in df.columns else 0)
    total = count_t1 + count_t2 + count_t3
    rprint(f"  {node}: {total} arms ({count_t1} as treat1, {count_t2} as treat2, {count_t3} as treat3)")

# Network edges
rprint(f"\nNetwork edges:")
edge_counts = Counter()
for _, row in df.iterrows():
    nodes = [row["treat1"], row["treat2"]]
    if pd.notna(row.get("treat3")):
        nodes.append(row["treat3"])
    for i in range(len(nodes)):
        for j in range(i+1, len(nodes)):
            edge = tuple(sorted([nodes[i], nodes[j]]))
            edge_counts[edge] += 1
for edge, count in edge_counts.most_common():
    rprint(f"  {edge[0]} vs {edge[1]}: {count} studies")

rprint(f"\nTop symptoms (for sensitivity analysis):")
for symptom, count in symptom_counter.most_common(15):
    rprint(f"  {symptom}: {count}")

# Save
df.to_csv(OUTPUT, index=False)
rprint(f"\nSaved: {OUTPUT} ({len(df)} studies)")

# Save symptom-level data
sdf = pd.DataFrame(symptom_data)
sdf.to_csv(OUTPUT_SYMPTOM, index=False)
rprint(f"Saved: {OUTPUT_SYMPTOM} ({len(sdf)} rows)")

# Save report
with open(REPORT, "w") as f:
    f.write("\n".join(report))
rprint(f"Saved: {REPORT}")
