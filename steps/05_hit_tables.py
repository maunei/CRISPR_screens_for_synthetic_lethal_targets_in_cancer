import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import (GZIP, RESULTS, DATA, AUTHORS, COUNTS, DEPMAP, TOOLS,
                    TOP_N, CONTROLS, out, need)
#!/usr/bin/env python3
"""A4: join CCA and delta-BAGEL2 per gene per screen; rank; flag genes called by
both. Corresponds to Figure 1A (CCA vs delta-BAGEL2 across 15 screens) and
Table 1 (the synthetic-lethal hits per driver)."""
import pandas as pd, numpy as np, os
A = os.path.join(RESULTS, "isogenic")
OUT = os.path.join(RESULTS, "hits"); os.makedirs(OUT, exist_ok=True)
screens = [s.strip() for s in
           open(os.path.join(RESULTS, "prepared", "screens.txt")) if s.strip()]
frames = []
for s in screens:
    cca = pd.read_csv("%s/%s/cca/cca_files/%s.cca.tsv.full.do_not_use" % (A, s, s),
                      sep="\t", low_memory=False)
    db  = pd.read_csv("%s/%s/bagel2/delta_bagel2.tsv" % (A, s), sep="\t")
    keep = ["Gene", "Score", "Number of sgRNAs", "Core Ess Or Noness",
            "Tumor Suppressor Gene", "Test median depletion", "Ctrl median depletion",
            "Both p-value", "Right p-value"]
    keep = [c for c in keep if c in cca.columns]
    m = cca[keep].merge(db[["GENE", "BF_control", "BF_test", "delta_BAGEL2"]],
                        left_on="Gene", right_on="GENE", how="outer")
    # Coalesce before dropping the right-hand key. The outer merge keeps genes BAGEL2
    # scored and CCA did not, but their name is in GENE; dropping it left 436 rows per
    # screen (6,544 over the 15) holding delta-BAGEL2 values with no gene name, which
    # then entered ranks and denominators.
    m["Gene"] = m["Gene"].fillna(m["GENE"])
    assert m["Gene"].notna().all(), "%d rows still have no gene name" % int(m["Gene"].isna().sum())
    m = m.drop(columns=["GENE"])
    # The two metrics do not cover the same genes: 6,544 rows carry no CCA Score, so one
    # shared denominator misstates one of the two ranks. Record each metric's own scored
    # population beside the ranks.
    m["n_cca_scored"] = int(m["Score"].notna().sum())
    m["n_dbf_scored"] = int(m["delta_BAGEL2"].notna().sum())
    assert not m.duplicated(["Gene"]).any(), "duplicate gene keys after the merge"
    m["screen"] = s
    # Non-targeting controls are not candidate genes: they are excluded BEFORE either
    # metric is ranked, so both rank over the same real-gene set. settings.yaml declares
    # them; until 15 Dec 2026 that setting was imported and never applied (review F6),
    # which left LacZ at rank 1 of some screens. Ranking cca_rank before the filter and
    # dbf_rank after left gaps in cca_rank at the dropped controls' positions - CCNE1
    # had 17,607 scored genes but a maximum rank of 17,610, missing 14386, 15524 and
    # 16368 - so the two metrics' ranks were not comparable.
    m = m[~m["Gene"].isin(CONTROLS)].copy()
    m["cca_rank"]   = m["Score"].rank(ascending=False, method="min")
    m["dbf_rank"]   = m["delta_BAGEL2"].rank(ascending=False, method="min")
    # "called" = top 50 by that metric, the threshold the paper uses for Figure S5E
    m["cca_top50"] = m["cca_rank"] <= TOP_N
    m["dbf_top50"] = m["dbf_rank"] <= TOP_N
    m["called_by_both"] = m["cca_top50"] & m["dbf_top50"]
    m.to_csv("%s/%s_hits.csv" % (OUT, s), index=False)
    frames.append(m)
    print("%-8s genes=%5d  CCA top50 n dbf top50 overlap=%2d  best CCA: %s"
          % (s, len(m), int(m["called_by_both"].sum()),
             ", ".join(m.nlargest(3, "Score")["Gene"].astype(str))))
big = pd.concat(frames, ignore_index=True)
big.to_csv(OUT + "/all_screens_hits.csv.gz", index=False, compression=GZIP)

print("\n=== top 10 by CCA score per screen (our Table 1 equivalent)")
rows = []
for s in screens:
    d = big[big["screen"] == s].nlargest(10, "Score")
    rows.append(dict(screen=s, top10=", ".join(d["Gene"].astype(str))))
t1 = pd.DataFrame(rows); t1.to_csv(OUT + "/table1_equivalent_top10_cca.csv", index=False)
for _, r in t1.iterrows():
    print("  %-8s %s" % (r["screen"], r["top10"]))

print("\n=== genes in the top 50 of both metrics, per screen")
both = big[big["called_by_both"]][["screen", "Gene", "Score", "cca_rank", "delta_BAGEL2", "dbf_rank"]]
both.sort_values(["screen", "cca_rank"]).to_csv(OUT + "/called_by_both_metrics.csv", index=False)
print(both.groupby("screen").size().to_string())
