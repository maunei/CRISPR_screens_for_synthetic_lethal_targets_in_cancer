"""Lesion categories for the 15 isogenic screens.

Taken from the paper, not assigned from first principles. Two sources agree:

  - Results, first paragraph (p790 text line 180): "DNA repair and cell cycle
    regulation (CCNE1, CDK12, FBXW7), chromatin remodeling (ARID1A, KMT2D), cell
    stress response and metabolism (KEAP1, STK11, IDH1, DNMT3A, TET2), and mRNA
    alternative splicing (SF3B1, SRSF2, U2AF1), as well as arm-level aneuploidies
    frequently observed in solid tumors (18q and 13q)."
  - Figure S5E legend key (p790 text line 4996), which gives the label wording used
    in the published figure: "Cell cycle/DNA repair", "Chromatin regulation",
    "Cell stress and metabolism", "mRNA alternative splicing", "Arm-level aneuploidy".

The figure's label wording is used here; the prose supplies the membership. The two
differ only in wording ("chromatin remodeling" in prose, "Chromatin regulation" in the
figure key).

Worth flagging for the report: DNMT3A and TET2 are DNA-methylation regulators and
would conventionally be called chromatin factors, but the authors place them under
cell stress and metabolism. Their assignment is followed here. Any reader who
regroups them will get different S5E boxes; the grouping is the authors' editorial
choice, not a property of the data.

3 + 2 + 5 + 3 + 2 = 15 screens, all accounted for.
"""

LESION_CATEGORY = {
    "CCNE1":  "Cell cycle/DNA repair",
    "CDK12":  "Cell cycle/DNA repair",
    "FBXW7":  "Cell cycle/DNA repair",
    "ARID1A": "Chromatin regulation",
    "KMT2D":  "Chromatin regulation",
    "KEAP1":  "Cell stress and metabolism",
    "STK11":  "Cell stress and metabolism",
    "IDH1":   "Cell stress and metabolism",
    "DNMT3A": "Cell stress and metabolism",
    "TET2":   "Cell stress and metabolism",
    "SF3B1":  "mRNA alternative splicing",
    "SRSF2":  "mRNA alternative splicing",
    "U2AF1":  "mRNA alternative splicing",
    "Chr18q": "Arm-level aneuploidy",
    "Chr13q": "Arm-level aneuploidy",
}

# order as the figure key lists them
CATEGORY_ORDER = [
    "Cell cycle/DNA repair",
    "Chromatin regulation",
    "Cell stress and metabolism",
    "mRNA alternative splicing",
    "Arm-level aneuploidy",
]

assert set(LESION_CATEGORY.values()) == set(CATEGORY_ORDER)
assert len(LESION_CATEGORY) == 15
