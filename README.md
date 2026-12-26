# CRISPR screens for synthetic lethal targets in cancer: an independent reproduction

This repository reproduces the computational analysis of **Desjardins, Bowlan *et al.*
(2026), *CRISPR-enabled genetic screens identify synthetic lethal targets across
frequently altered cancer drivers***

([bioRxiv 2026.01.25.701589v1](https://www.biorxiv.org/content/10.64898/2026.01.25.701589v1),
[doi:10.64898/2026.01.25.701589](https://doi.org/10.64898/2026.01.25.701589)).


━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

**Note:** An additional analysis of interest regarding the topic of ADC (Antibody Drug Conjugates)
for the reproducibility of paper:  
**Spatial transcriptomics uncovers pharmacokinetic and tumor-intrinsic determinants of resistance to trastuzumab deruxtecan in breast cancer, Park et al. (2026)**

can be accessed here:

https://github.com/maunei/Spatial_transcriptomics_ADC_treatment_Breast_cancer

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

The analysis here starts from the authors' deposited single-guide RNA (sgRNA) read counts
from their Clustered Regularly Interspaced Short Palindromic Repeats (CRISPR) screens
([doi:10.17632/k6wm46g4tw.1](https://doi.org/10.17632/k6wm46g4tw.1)), downloads everything
else it needs, verifies each file against a recorded checksum, runs every analysis, and
finishes by comparing what it computed with what the authors published.

The workflow includes the downloads, the software recipe, every analysis step and the
comparisons, so that each number can be regenerated and checked.

**The authors' results are never fed back into the computation.** Their published score
tables are opened only to compare against, never to compute from: by the comparison
scripts at the end, and by the four steps that report a comparison of their own (07, 10,
15 and 16, for the controls, the Chronos scores and the base-editing screen). Their
cell-line group definitions are a different matter — those are a design decision rather
than a result, so step 09 does read them, and the figure and text mark that distinction
wherever it matters.

The workflow was created under interactive human supervision with artificial intelligence
(AI) assistance. **Claude Opus 5** (medium reasoning), through the claude-science plugin,
wrote and ran the code. Two other assistants reviewed it independently, each a different
model from a different developer: **Antigravity** with **Gemini 4 Neon** (high reasoning),
and **codex-cli** with **GPT 6.3 / Astra**. They were given proposed changes together with
the evidence behind them and asked to construct inputs that would break a check, which is
why each check was driven against deliberately damaged input; where they agreed but could
point to no primary source — the paper's
text, the deposited data, a tool's source, or a test that fails before a change and passes
after — the question was left open rather than settled by consensus. It was run using the
high-performance computing resources of the Digital Research Alliance of Canada
(alliancecan.ca).

Sections marked with a triangle open on a click. They hold the detail: definitions, the
numbers behind a statement, and the reasoning for a choice.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

**What came out of it**

| What was recomputed | Compared against | Outcome |
|---|---|---|
| CRISPR Count Analysis (CCA) scores of the 15 isogenic screens | the authors' per-driver score tables (`media-1.xlsx`) | **15 of 15 identical**, largest difference 9 × 10⁻¹⁸ |
| CCA scores of the drug screen | Supplementary Table 3 (`media-4.xlsx`) | identical, largest difference 1 × 10⁻¹⁶ |
| DrugZ scores of the drug screen | Supplementary Table 3 (`media-4.xlsx`) | `normZ` r = 0.999994 (max difference 0.02); `sumZ` r = 0.999998 (max difference 0.05) |
| Gene-level differential Bayesian Analysis of Gene Essentiality 2 (ΔBAGEL2) Bayes factors | the same score tables (`media-1.xlsx`) | agree as closely as the authors' undeclared random seed permits (6.2) |
| Base-editing guide log₂ fold changes (DESeq2) | Supplementary Table 4 (`media-5.xlsx`) | r = 1.000000, largest difference 0.0015 |
| Cancer Dependency Map (DepMap) ΔChronos scores, on the authors' cell-line groups | the median Chronos column of `media-1.xlsx` | identical in all 14 drivers, r = 1.000000 |
| The partner genes the paper names | their rank in their own screen (section 5) | 7 of 7 present |

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

**Three things the paper does not state, which a reproduction has to settle**

1. **One parameter of the scoring tool decides whether the screens reproduce at all.**
   Left at its default the tool caps control counts; KEAP1 then agrees with the authors at
   r = 0.9596 and recovers 39 of their top 50 hits. Set to 0,
   every screen reproduces exactly. The authors do not state the value, but only one of the two reproduces their
   tables, so that is the one this workflow uses. Section 6.1.

2. **The random seed of the Bayes-factor tool is not published.** BAGEL2 seeds itself from
   the clock, so its gene-level scores cannot be reproduced to the last decimal by anyone,
   including the authors. What can be shown is that our disagreement with them is of the
   same size as the tool's disagreement with itself between two seeds. Section 6.2.

3. **Which replicate carried which second-round polymerase chain reaction (PCR2) primer in the base-editing screen.** The paper
   models the primer as a covariate but does not record the assignment, so it is inferred
   from the data; only with it do the published DESeq2 values reproduce. Section 4.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## Run everything: quick start

```bash
git clone https://github.com/maunei/CRISPR_screens_for_synthetic_lethal_targets_in_cancer.git
cd CRISPR_screens_for_synthetic_lethal_targets_in_cancer

# 1. your cluster: account, notification address, where scratch lives.
#    Put your own values in settings.local.yaml, which is never committed:
cp settings.local.yaml.example settings.local.yaml && nano settings.local.yaml

# 2. build the software environments (about 25–60 minutes, once)
bash envs/make_environments.sh

# 3. run it. Each stage waits for the one before. Export RUN_ID yourself, once:
#    submit.sh makes its own if you do not, and a child process cannot hand one
#    back to this shell, so the four stages would each get a different identifier
#    and the last one would refuse to start.
export RUN_ID="release-$(date -u +%Y%m%dT%H%M%SZ)"
set -euo pipefail   # without pipefail a failed submission would be hidden by the pipe
J1=$(jobs/submit.sh jobs/01_fetch_and_verify.sbatch --parsable | tail -1)
J2=$(jobs/submit.sh jobs/00_prepare.sbatch        --parsable --dependency=afterok:$J1 | tail -1)
J3=$(jobs/submit.sh jobs/03_isogenic_array.sbatch --parsable --dependency=afterok:$J2 | tail -1)
jobs/submit.sh      jobs/04_downstream.sbatch     --parsable --dependency=afterok:$J3 | tail -1
```

`jobs/submit.sh` passes the run identifier, the account and the notification address to
every stage. The last stage refuses to start unless each screen it is about to read
carries the identifier it was given at submission, so a half-finished or left-over set of
results cannot be mistaken for a fresh one. Give each new run a new identifier.

Each stage's start and finish are recorded in the scheduler output under `logs/`. A first
run has to download about 2.2 GB; a later run with the inputs already present skips that.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## Overview of the analysis

![The workflow of the reproduction](figures/fig_workflow.png)

*The three deposits at the top are downloaded and checked against recorded checksums
(Secure Hash Algorithm 256-bit [SHA-256] and Message-Digest 5 [MD5]), then prepared in
Stage 2 (all 15 isogenic screens, the drug screen, and the base-editing screen) and run
down the figure. The dashed amber line marks where the authors' own tables enter:
`media-3.xlsx`, which defines the DepMap cell-line groups and is read by the analysis, and
`media-1.xlsx`, `media-4.xlsx` and `media-5.xlsx`, which are their published results and
are compared against (in `checks/` for isogenic and drug screens, and inside
`steps/16_deseq2.R` for base editing).*

Four separate lines of evidence run through that figure. They ask different questions, and
it is worth holding them apart before the detail:

| Line of evidence | The question it asks | How it is scored | What comes out |
|---|---|---|---|
| 15 isogenic knockout screens | which genes a cell cannot do without once one driver gene is altered, against an otherwise matched background | BAGEL2 and CCA, altered arm against control arm | a differential score for every gene, in every driver context |
| the drug screen | which gene knockouts change how cells respond to a PKMYT1 inhibitor | DrugZ and CCA, paired | a sensitising or protecting score for every gene |
| the base-editing screen | which single amino-acid changes in FBXW7 change the response to lunresertib | DESeq2 on guide counts, with the amplification primer accounted for | a fold change for every guide |
| the DepMap comparison | whether those same dependencies are visible across unrelated cancer cell lines | Wilcoxon rank-sum test on Chronos scores, then Benjamini–Hochberg | a differential dependency for every gene and driver |

The first three come from the authors' own experiments; the fourth brings in an outside
dataset. The isogenic screens carry the most weight because the two arms differ by one
engineered change against the same genetic background, so a difference between them has
few other explanations. The DepMap comparison asks a harder question of messier material —
cell lines that differ from one another in thousands of ways besides the driver — so
agreement there is strong evidence and absence of agreement is weak evidence. Section 6.5
returns to that asymmetry.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 1. The problem the paper is trying to solve

Cancers are driven by a small number of broken genes. Some are broken by being lost, some
by being switched permanently on, some by being copied many times over. For a handful of
these drivers there are drugs. For most there are none, and for a particular reason: when
a gene is **lost**, there is nothing left for a drug to bind. You cannot inhibit an
absence.

**Synthetic lethality** (SL) is the way around this. Two genes are synthetically lethal when a
cell survives losing either one alone, but dies when it loses both. If a tumour has
already lost gene A, and gene B is synthetically lethal with A, then a drug against B
kills the tumour and spares healthy tissue — because healthy cells still have A and can
tolerate losing B. The loss the tumour already carries becomes the thing that makes it
vulnerable.

The clinical proof of this idea is inhibitors of PARP (poly(ADP-ribose) polymerase, a
DNA-repair enzyme) in breast and ovarian cancers with a mutated *BRCA1* or *BRCA2*
(BReast CAncer genes 1 and 2): the tumour has lost one DNA-repair route, the drug blocks the other, and the
tumour dies while normal cells carry on. The paper's question is whether such partners
exist for **fifteen other** frequently altered drivers, and how to find them
systematically.

<details>
<summary>How a CRISPR knockout screen finds them</summary>

A CRISPR screen is a way of asking "which genes does this cell need?" — for every gene at
once, in a single experiment.

1. **Build a library.** For each target gene, design several short guide RNAs
   that direct the Cas9 enzyme to cut that gene and disable it. This paper uses the Toronto
   KnockOut version 3 (TKOv3) library: **71,090 guides covering 18,043 human genes**, roughly
   four guides per gene, plus 3 non-targeting controls (`LacZ`, `luciferase`, `EGFP`) —
   18,046 unique gene labels in total.
2. **Deliver the library into a population of cells.** The paper does this by lentiviral
   transduction, at a multiplicity of infection of about 0.3, so that most cells that take
   up anything take up a single guide and lose a single gene. The population becomes
   millions of single-gene knockouts growing together.
3. **Let them grow**, here from the initial time point (`T0`) to day 18 (`T18`; the paper's
   Results text writes `T18–21`, while Methods specifies 18 days and all deposited count
   columns use `T18A`/`T18B`).
4. **Count the guides** at the start and at the end. The guide-bearing region is amplified
   by PCR and sequenced — the paper used an Illumina NextSeq500 — and the number of reads
   per guide is how abundant that guide was. A cell whose knocked-out gene was essential
   stops dividing or dies, so its guide becomes rarer. A gene whose guides *drop out* is a
   gene the cells needed.

The read counts of those guides, at the start and the end, are the deposited data this
workflow begins from. Everything downstream is arithmetic on those counts.

</details>

<details>
<summary>Why the screens come in pairs, and what "isogenic" means</summary>

Knowing a gene is essential is not enough — most essential genes are essential in every
cell, and a drug against one would be toxic everywhere. What matters is a gene that is
essential **only when the driver is broken**.

So each screen is run twice, in two cell lines that are as close to identical as possible
and differ in one deliberate way: one carries the driver alteration, the other does not.
That pair is called **isogenic**, meaning same genetic background. Subtracting one from
the other leaves the effect of the driver alteration and cancels everything else — growth
rate, culture conditions, the quirks of that cell line.

This paper uses **15 such pairs**, covering drivers altered in many different
tumour types, including losses (*ARID1A*, *FBXW7*, *STK11*, *CDK12*; and *KEAP1*, whose
pair is built the other way round, by putting the gene back into a cell line that had lost
it), changes to
RNA splicing (*SF3B1*, *SRSF2*, *U2AF1*), changes to the machinery that marks DNA and
chromatin (*DNMT3A*, *TET2*, *KMT2D*, *IDH1*), an amplification (*CCNE1*), and the loss of
whole chromosome arms (chromosome 13q and 18q).

</details>

<details>
<summary>Three further experiments in the paper</summary>

- **A chemogenomic screen.** Instead of comparing two cell lines, compare treated and
  untreated. Cells are screened with and without RP-6175, an analog of lunresertib
  (RP-6306), which inhibits the PKMYT1 enzyme. A gene whose loss makes cells far more sensitive to the drug
  is doing something the drug also does. This is the paper's second, independent line of
  evidence for one of its main claims.
- **A base-editing screen.** Rather than cutting a gene out entirely, change single
  letters of its sequence, to ask which precise amino-acid changes matter.
- **A check against independent tumour cell lines.** DepMap is a public resource holding
  CRISPR screens of more than a thousand human cancer cell lines. If a partner found in a
  clean isogenic pair is real, cell lines that happen to carry the same driver alteration
  should also depend on it. Section 6.5 is about what happens when you test that.

</details>

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 2. What the paper claims

| | The claim | Where in the paper |
|---|---|---|
| 1 | Fifteen isogenic pairs can be screened and scored consistently, giving a catalogue of candidate synthetic lethal partners per driver | Table 1 and Figure 1; the per-driver score tables deposited as `media-1.xlsx` |
| 2 | Loss of *ARID1A* creates a dependency on **GFPT1** | Figures 2, S6 |
| 3 | Loss of *STK11* creates a dependency on **MARK2** | Figures 3, S7 |
| 4 | Loss of *FBXW7* creates a dependency on **PKMYT1**, supported by a second, drug-based screen | Figures 4 and 5; Supplementary Table 3 (`media-4.xlsx`) |
| 5 | Amplification of *CCNE1* creates a dependency on the **APC/C**, the anaphase-promoting complex/cyclosome: UBE2C, UBE2S, ANAPC7 and ANAPC15 are named as top hits in Table 1 and Figure 1A, and UBE2C and UBE2S are carried into the validation of Figure 6 | Table 1, Figure 1A, Figure 6 |
| 6 | Some hits are visible in independent DepMap tumour cell lines, but many are not. The authors attribute the absences to a lower signal-to-noise ratio and a higher false-negative rate in DepMap, and their Limitations note that screens in cultured cells can give false negatives and false positives alike | Supplementary Table 2 (`media-3.xlsx`), main text and Limitations |

This reproduction regenerates the computational evidence for every row: the catalogue of
claim 1, the specific partners of claims 2 to 5 with their rank in their own screen, and
the DepMap comparison of claim 6. The laboratory experiments that support claims 2 to 5 —
the survival assays, the immunoblots, the mouse studies — cannot be reproduced from
deposited data, and no attempt is made to.

<details>
<summary>Which downloaded file is which supplementary table</summary>

The paper's supplementary files are served by bioRxiv under its own names, `media-1.xlsx`
to `media-9.xlsx`, which are the names used throughout this document and in `input/`. The
authors' own numbering is different, and the two do not line up: there is no file called
"Supplementary Table 3" in the download, and no table called `media-4` in the paper.

| Downloaded as | The authors call it | What it holds | Used here |
|---|---|---|---|
| `media-1.xlsx` | the score tables behind Table 1 and Figure 1 | one sheet per driver: CCA, ΔBAGEL2 and median ΔChronos per gene | compared against, at the end |
| `media-2.xlsx` | Supplementary Table 1 | how each isogenic pair was engineered | background only |
| `media-3.xlsx` | Supplementary Table 2 | the DepMap cell lines of each test and control group, and the criteria | read by the analysis (section 6.6) |
| `media-4.xlsx` | Supplementary Table 3 | the drug (chemogenomic) screen: CCA, sumZ, normZ and `fdr_synth` per gene | compared against, at the end |
| `media-5.xlsx` | Supplementary Table 4 | the FBXW7 base-editing screen, DESeq2 per guide | compared against, at the end |
| `media-6.xlsx` | Supplementary Table 5 | cell lines and culture conditions | background only |
| `media-7.xlsx` | Supplementary Table 6 | sgRNAs and PCR primers used for gene editing | background only |
| `media-8.xlsx` | Supplementary Table 7 | gene-editing efficiencies | background only |
| `media-9.xlsx` | the Key Resource Table | antibodies, reagents, software | background only |

Only the four marked "compared against" or "read by the analysis" enter the workflow at
all. The other five are downloaded, checked for structure and left alone, so that the
deposit is archived whole.

</details>

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 3. The steps, and what each is for

Every step writes into its own folder under `results/`, so the folder name and the step
file line up. Each step below says what it does, which of our files it writes, and which
of the authors' tables that file is checked against.

<details>
<summary>Where each step's code and output live</summary>

```
jobs/01_fetch_and_verify.sbatch   input/                     the three deposits, checksum-verified
jobs/00_prepare.sbatch            results/prepared/          counts reshaped, one table per screen
jobs/03_isogenic_array.sbatch     results/isogenic/          15 screens x (BAGEL2, CCA)
jobs/04_downstream.sbatch
  steps/04_screen_qc.py           results/qc/                depth, replicate agreement, PCA
  steps/05_hit_tables.py          results/hits/              ranked hits per screen
  steps/06_recurrence.py          results/recurrence/        genes recurring across screens
  steps/07_control_artefact.py    results/control_artefact/  non-targeting controls
  steps/08_densities.py           results/densities/         score distributions by gene class
  steps/09_depmap_groups.py       results/depmap_groups/     cell-line groups, ours and theirs
  steps/10_chronos.py             results/chronos/           DepMap differential Chronos
  steps/11_concordance.py         results/chronos/           groups' effect on the result
  steps/12_isogenic_vs_depmap.py  results/depmap_compare/    the two approaches side by side
  steps/13_depmap_power.py        results/depmap_compare/    how much the test could see
  steps/14_chemogenomic.sh        results/chemogenomic/      drug screen: CCA and DrugZ
  steps/15_stage_baseediting.py   results/baseediting/       base-editing screen: reshape counts & stage media-5 targets
  steps/16_deseq2.R               results/baseediting/       base-editing screen: primer clusters, DESeq2 & media-5 check
  steps/17_claim_check.py         results/claim_check/       each named partner, and its rank
  checks/*.py                     logs/<job>/                our numbers against the authors' (isogenic & drug screens)
jobs/05_seed_stability.sbatch     results/seed_stability/    seed 42 against seed 99 (optional,
  steps/18_seed_stability.py                                 needs a second array under seed 99)
```

*Note on numbering: there is no `steps/03_*` because Stage 3 runs BAGEL2 and CCA directly
inside `jobs/03_isogenic_array.sbatch`; similarly `jobs/` runs `01_fetch_and_verify` before
`00_prepare` (and has no `02_*.sbatch`) because the fetch job was added ahead of preparation.*

</details>

### Getting the data  ·  `jobs/01_fetch_and_verify.sbatch`

**What.** Downloads the authors' 17 read-count workbooks from Mendeley Data
([doi:10.17632/k6wm46g4tw.1](https://doi.org/10.17632/k6wm46g4tw.1)), the paper's nine
supplementary tables from bioRxiv, and four DepMap 24Q2 tables from figshare. Then checks
every one against a recorded checksum before anything is computed.

**Why it is a step and not an instruction.** The download is the part of a reproduction
most likely to rot: deposits move, file IDs are retired, an archive's internal layout
changes. Making it a job means it is run, logged and checked like everything else. The
Mendeley archive, for instance, nests the three screen folders inside a single directory
named after the paper's title; the fetch script flattens it, and without that no later
step finds a single count file.

The nine supplements have **no published checksums**, so `input/verify_inputs.py` checks
presence for all nine and verifies workbook sheet structure for the four used supplements
(`media-1`, `media-3`, `media-4`, `media-5`). The script says so rather than implying a
guarantee it cannot give.

**Where this reproduction begins.** The deposit holds counts of reads per guide, not the
sequencing reads themselves. Everything upstream of those counts — splitting the reads by
sample, aligning them, filtering them and counting them per guide — is therefore outside
what can be checked here, and an error made there would be inherited by this workflow
without showing up in any comparison below. What is reproduced is the path from the
deposited counts to the published tables.


### Putting the counts in order  ·  steps 01, 02 → `results/prepared/`

**What.** The deposit comes in two shapes. The 15 isogenic workbooks are
already a grid — one row per guide, one column per sample — while the chemogenomic and
base-editing workbooks are long, one row per guide per sample, and have to be pivoted.
These steps bring both to the one table per screen that the scoring tools read, write the
replicate map each tool needs, and write the list of screens the rest of the workflow
iterates over.

**The repair that has to happen first.** Three gene symbols were turned into Excel dates
in the deposited chemogenomic workbook (`PKMYT1i_COLhTERT_sgRNA_readcounts.xlsx`, 60 cells
across 3 genes × 4 guides × 5 samples): DEC1, MARC1 and MARC2 are stored as date values
(all 15 isogenic workbooks have zero date-corrupted gene symbols). Both preparation steps
inspect every cell in the `Gene` column, map each known date back by its month and day,
and stop rather than guessing if an unmapped date value appears. The Chr13q screen also
needs its unpaired `clone1.H11 T0` arm handled separately.


### Scoring the screens  ·  `jobs/03_isogenic_array.sbatch` → `results/isogenic/`

**What.** For each of the 15 screens, two independent scoring methods:

- **BAGEL2** computes, for every gene, a Bayes factor: how much more consistent the
  observed guide dropout is with the gene being essential than with it being neutral. It
  is run separately on the mutant arm and the parental arm, and the difference between the
  two is the quantity of interest — a gene essential in both arms is not a synthetic
  lethal partner.
- **CCA** (`crisprCountsAnalysis`) scores the same comparison a second way. Two methods
  that disagree are a warning; two that agree make a hit more credible.

**Compared against.** The authors' per-driver score tables (`media-1.xlsx`), one sheet per
driver, in the `CCA` and `BAGEL2 BFS (Test-Control)` columns. Our per-screen output is
`results/isogenic/<driver>/`, and the comparison itself is section 4.

**Two parameters that are not defaults.** BAGEL2 seeds its sampler from the clock unless
told otherwise, so two runs of identical data give different Bayes factors; this workflow
declares the seed in `settings.yaml`. CCA caps control counts unless `MAX_CONTROL_RATIO`
is set to 0; with the cap on, the screens do not reproduce the authors' tables, and with
it off they reproduce exactly. Both are explained in section 6.1 and 6.2.

Each screen records itself as finished only once both tools have succeeded, writing a
small file naming the run, the input it consumed and the outputs it produced. Section 7
explains what that is for.


### Is each screen any good?  ·  step 04 → `results/qc/`

**What.** Read depth per sample, how well replicates agree, how cleanly known-essential
genes separate from known-non-essential ones, and a principal-component analysis (PCA) of all
30 arms.

**Compared against.** Figures S5A–C of the paper, which are published as pictures rather
than tables, so the comparison is qualitative — the same shape, not the same numbers. The
paper's Figure S5B labels 30 points, the mutant and the parental arm of every
screen, which is what our PCA covers too. Both show the same thing: the arms group by
**cell line** rather than by which driver was altered, and a mutant arm sits far closer to
its own parental arm than to any other screen.

**Why.** A screen where essentials and non-essentials do not separate has not worked, and
its hits mean nothing. This is the step that would catch that.


### Which genes are hits  ·  steps 05, 06 → `results/hits/`, `results/recurrence/`

**What.** Combines both scores into one table per screen, ranks the genes, and then asks
which genes come up as hits in more than one screen.

**Compared against.** The paper reports, for Figure S5E, that 24 genes appear in the top
50 of more than two screens. Ranking by CCA we find **24**; ranking by ΔBAGEL2 we
find 15, which is the seed-dependent metric of section 6.2.

**Why recurrence matters both ways.** A gene that is a hit in many unrelated screens is
either a genuinely general vulnerability or an artefact of the method. Step 07 exists to
tell those apart.


### Do the controls behave?  ·  steps 07, 08 → `results/control_artefact/`, `results/densities/`

**What.** The library includes guides that target nothing — LacZ, luciferase and EGFP (enhanced green fluorescent protein),
which are not human genes. They should score as neutral. Step 07 checks whether they do,
and whether the number of guides a gene has affects its score.

**Compared against.** The authors' own score tables (`media-1.xlsx`), which contain the
same control entries. Section 6.3 gives their ranks there beside ours.


### Do the hits hold up elsewhere?  ·  steps 09–13 → `results/depmap_groups/`, `results/chronos/`, `results/depmap_compare/`

**What.** Splits over a thousand DepMap cell lines into two groups for each driver, then
asks whether the partners found in the clean isogenic pairs are also more essential in the
cell lines that carry that driver alteration.

The paper's own names for those groups are used throughout here: the **test** group is the
cell lines positive for the genetic lesion — that is, the ones carrying the driver
alteration — and the **control** group is those that are wild-type for it. Supplementary
Table 2 (`media-3.xlsx`) lists both, together with the criteria used to decide which cell
line goes where.

**Compared against.** Two things. Run on the authors' own cell-line groups, our
differential Chronos scores match the `Median Chronos Score (Test-Control)` column of
`media-1.xlsx` exactly, in all 14 drivers. The cell-line groups are compared against Supplementary Table 2
(`media-3.xlsx`), which is where our rebuilt groups differ for some drivers; section 6.6
gives the driver-by-driver comparison.


### The drug screen, base editing, and the named claims  ·  steps 14–17

**What.** DrugZ and CCA on the chemogenomic screen; DESeq2 on the base-editing screen; and
finally a step that looks up each partner the paper names and reports its rank in the
screen it belongs to.

**Compared against.** The drug screen against Supplementary Table 3 (`media-4.xlsx`), in
its `CCA Score`, `sumZ` and `normZ` columns; the base-editing screen against Supplementary
Table 4 (`media-5.xlsx`), in its DESeq2 columns; and each named partner against the rank
the paper's own figures imply for it.

**Why the last one exists.** It is easy for a reproduction to produce thousands of
plausible numbers and never answer the question a reader actually has, which is whether
the paper's specific claims survive. Step 17 answers exactly that, and fails if a partner
the paper names is missing from its own screen.


━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 4. Does it reproduce?

**Yes, for everything that can be compared.** The scores the authors published as tables
were recomputed here from the deposited read counts and come back the same, with two
exceptions the paper itself leaves open. Row by row:

| Our analysis | Our output | The authors' table | Agreement |
|---|---|---|---|
| CCA, 15 isogenic screens | `results/isogenic/<driver>/cca/` | `media-1.xlsx`, column `CCA` | **15 of 15 screens identical**; largest difference on any gene in any screen 9 × 10⁻¹⁸; top 50 hits 50 of 50 in every screen |
| ΔBAGEL2, 15 isogenic screens | `results/isogenic/<driver>/bagel2/` | `media-1.xlsx`, column `BAGEL2 BFS (Test-Control)` | median r = 0.9984 across screens; not exact, and cannot be — section 6.2 |
| Differential Chronos, 14 drivers, using the authors' cell-line groups | `results/chronos/` | `media-1.xlsx`, column `Median Chronos Score (Test-Control)` | identical in all 14, r = 1.000000, largest difference 0.0000 |
| CCA, drug screen | `results/chemogenomic/cca/` | `media-4.xlsx`, column `CCA Score` | identical, largest difference 1 × 10⁻¹⁶ |
| DrugZ, drug screen | `results/chemogenomic/drugz/` | `media-4.xlsx`, columns `normZ`, `sumZ (additive inverse)` | r = 0.999994 (`normZ`, max difference 0.02) and 0.999998 (`sumZ` after negation, max difference 0.05), reflecting DrugZ's row-order sensitivity plus two-decimal rounding (unit 0.01) |
| DESeq2, base-editing screen | `results/baseediting/` | `media-5.xlsx`, DESeq2 columns | over 182 guides, log₂ fold change r = 1.000000, largest difference 0.0015 — but only with the PCR2 primer group modelled as a covariate (see below); without it, r = 0.84 |
| The 7 named partner genes | `results/claim_check/` | the figures those claims rest on | 7 of 7 present in their own screen, at the ranks in section 5 |

Three of those rows needed something the paper does not record. Two are set out in section
6: the scoring parameter of 6.1 and the random seed of 6.2. The third is the base-editing
screen: the paper models the PCR2 forward primer of each replicate as a covariate but does
not say which replicate carried which primer. The grouping is therefore inferred from the
data, where the replicates fall into three clean groups, and only with that covariate in
the model do the DESeq2 values reproduce: r = 1.000000 with it, 0.84 without.
What that grouping implies for the drug comparison itself is section 6.7. A fourth part,
the DepMap cell-line grouping of section 6.6, had to be rebuilt from stated criteria
rather than copied.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 5. The paper's named claims, as this workflow finds them

Each gene below is one the paper names as a synthetic lethal partner. The rank is its
position in the screen it belongs to, computed here from the deposited counts.

| Claim in the paper | Screen | Gene | CCA rank | ΔBAGEL2 rank | Figure |
|---|---|---|---:|---:|---|
| ARID1A loss -> GFPT1 | ARID1A | `GFPT1` | 1 of 17,608 | 1 of 18,043 | Fig 2, S6 |
| STK11 loss -> MARK2 | STK11 | `MARK2` | 1 of 17,606 | 3 of 18,043 | Fig 3, S7 |
| FBXW7 loss -> PKMYT1 | FBXW7 | `PKMYT1` | 23 of 17,603 | 247 of 18,043 | Fig 4, 5 |
| CCNE1 amplification -> APC/C | CCNE1 | `UBE2C` | 30 of 17,607 | 2 of 18,043 | Table 1, Fig 1A, Fig 6 |
| CCNE1 amplification -> APC/C | CCNE1 | `UBE2S` | 5 of 17,607 | 8 of 18,043 | Table 1, Fig 1A, Fig 6 |
| CCNE1 amplification -> APC/C | CCNE1 | `ANAPC7` | 22 of 17,607 | 85 of 18,043 | Table 1, Fig 1A |
| CCNE1 amplification -> APC/C | CCNE1 | `ANAPC15` | 14 of 17,607 | 26 of 18,043 | Table 1, Fig 1A |

*Rank is within that screen, out of the genes carrying a score by that metric. A rank in
the single or low double digits, out of roughly eighteen thousand genes, is a strong hit.*

**Do the authors get the same?** By CCA, exactly. Ranking their own published table
(`media-1.xlsx`) the same way puts all 7 of them at the same rank as
ours, because the underlying scores are identical. By ΔBAGEL2 the ranks differ a
little — ours 1, 3, 247, 2, 8, 85, 26, in the order of the table above, against theirs
1, 2, 285, 7, 1, 36, 18 — which is the seed effect of section 6.2 rather than a disagreement
about which genes are hits. PKMYT1 is the only one outside the top 50 by
ΔBAGEL2 in both tables, while ranking inside it by CCA in both — part of why the paper's
evidence for the FBXW7 claim rests on the drug screen as well. ANAPC7 falls outside that
mark in our ranking but not in theirs, which is the seed effect again.

**The chemogenomic screen, the paper's second line of evidence for FBXW7–PKMYT1.** This is
the drug screen of Supplementary Table 3 (`media-4.xlsx`): COL-hTERT cells screened with
and without RP-6175. Our ranks come from our own run of that screen
(`results/chemogenomic/`), and beside each is the rank of the same gene in the authors'
published table, ranked the same way — by CCA score, and by normZ in the sensitising
direction.

| Metric | Gene | Role in the paper | Our rank | Their rank (`media-4.xlsx`) |
|---|---|---|---:|---:|
| CCA | `FBXW7` | the claim: loss sensitises to the drug | 46 of 17,614 | 46 of 17,611 |
| DrugZ | `FBXW7` | the claim: loss sensitises to the drug | 8 of 18,043 | 8 of 17,611 |
| CCA | `PKMYT1` | the drug's own target, for contrast | 62 of 17,614 | 62 of 17,611 |
| DrugZ | `PKMYT1` | the drug's own target, for contrast | 40 of 18,043 | 39 of 17,611 |
| CCA | `LCMT1` | labelled in the paper's Figure 4A | 3 of 17,614 | 3 of 17,611 |
| DrugZ | `LCMT1` | labelled in the paper's Figure 4A | 1 of 18,043 | 1 of 17,611 |
| CCA | `PTPA` | labelled in the paper's Figure 4A | 2 of 17,614 | 2 of 17,611 |
| DrugZ | `PTPA` | labelled in the paper's Figure 4A | 10 of 18,043 | 10 of 17,611 |
| CCA | `TIPRL` | labelled in the paper's Figure 4A | 5 of 17,614 | 5 of 17,611 |
| DrugZ | `TIPRL` | labelled in the paper's Figure 4A | 7 of 18,043 | 7 of 17,611 |

*9 of the 10 ranks are identical. The one that differs is PKMYT1
by DrugZ, one place apart. DrugZ writes normZ to two decimals, so both tables are rounded:
in theirs PKMYT1 (-3.71) lands on the same value as `BICRA` and ties in
rank, while in ours it reads -3.70 and falls one place behind. Why the three "out of"
counts differ: `media-4.xlsx` carries 17,613 rows total (17,611 human genes plus `EGFP`
and `luciferase`, excluded when computing the authors' ranks above), DrugZ scores all
18,043 human genes, and our CCA trimmed output (`CG1.cca.tsv`) carries 17,614 rows before
control filtering.*

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 6. Seven things worth knowing about these numbers

### 6.1 One parameter decides whether the screens reproduce

`crisprCountsAnalysis` takes a parameter, `MAX_CONTROL_RATIO`, whose documented default is
a sentinel value. For the kind of screen used here that sentinel resolves to 1.0, which
caps control counts; for chemical screens it resolves to 0.0, which does not. The paper
does not state which was used.

Run with the cap, KEAP1 agrees with the authors at r = 0.9596 over the genes carrying
signal, with a largest single-gene disagreement of 1.52, and recovers
39 of their top 50 hits. Run without it, the same screen
reproduces exactly: r = 1.000000, largest disagreement 0.000000,
50 of 50. The workflow sets it to 0 and records why in the job
file. The capped figures come from a separate run kept outside this repository; the
uncapped ones are this release run.

<details>
<summary>Why this was not obvious, and what hid it</summary>

A correlation computed over all genes read r = 1.000000 for every screen *even with the
wrong setting*, because CCA subtracts a large constant from every gene whose median
depletion is negative. That subtraction dominates the correlation: it measures the gap
between two groups of genes, not the agreement of the scores within them. The check now
evaluates the genes that carry signal, and compares the ranked hit lists, rather than
reporting an all-gene correlation that cannot fail.

</details>

### 6.2 The Bayes factors agree as closely as an undeclared seed allows

BAGEL2 resamples its training set — by default ten-fold cross-validation, with
bootstrapping available as an option — and seeds the generator from the clock unless
`--seed` is given. Two runs on identical data therefore differ. The authors publish no
seed, so an exact reproduction of their Bayes factors is not possible in principle.

![Agreement with the authors, beside BAGEL2's seed-to-seed agreement](figures/fig_bagel2_agreement.png)

*Each screen twice: filled, how closely our ΔBAGEL2 values match the authors'; open, how closely two runs of BAGEL2 on identical input match each other when only the random seed differs. The two are computed over different gene sets — every gene scored, against the genes the authors' table carries — so they are read as orders of magnitude, not as one bounding the other.*

What can be done is to measure how much the seed alone moves the result and set the
disagreement with the authors beside it. Running the whole array twice under two different
seeds gives a median agreement of 0.9981 across screens, with the noisiest
screen, CCNE1, at 0.9055. Agreement with the authors is 0.9984 and
0.9154 for the same two — the same order of magnitude.

The two comparisons are not like for like: the seed-to-seed one covers every gene BAGEL2
scores, the author comparison only the genes their table carries, so this says that the
disagreement is of the size the seed alone produces, not that the seed is the whole of it.
It is also why CCNE1 looks like the worst-reproducing screen. It is not: it is the screen
where the method itself is least determined.

### 6.3 The non-targeting controls rank as genes, in our tables and in the authors'

The TKOv3 library includes guides that target nothing: LacZ, luciferase and EGFP, which
are not human genes. They should be neutral, and the hit tables here exclude them before
ranking.

This is not a difference between our run and the authors'. Two of the three — luciferase
and EGFP — are carried in their own published tables as well, ranked among the genes, and
in some screens they rank high. In the `BAGEL2 BFS (Test-Control)` column of
`media-1.xlsx`, luciferase ranks 1 and EGFP ranks 2 in the STK11 screen; luciferase ranks
7 in the SRSF2 screen: entries whose guides target nothing, at the very top of a screen.
In the 17,612-row KEAP1 sheet the same entries fall to the very bottom — EGFP at rank
17,611 and luciferase at rank 17,612 — so the effect is far from uniform. Our CCA scores place them exactly where the
authors' do, those scores being identical; their ΔBAGEL2 ranks move with the seed, like
every other gene's. The Bayes factor grows with the number of guides a
"gene" carries, and these carry 22 to 96 against a typical four, which is enough to lift
them.

The paper does not discuss these entries. Reporting them is not a correction of anything:
the published hit lists in the figures are not affected, and `results/control_artefact/`
simply records where the controls fall so that a reader ranking the deposited table
themselves is not surprised by them.

### 6.4 The drug screen's published false discovery rate (FDR) column is the intermediate, not the result

`media-4.xlsx` reports a column named `fdr_synth`. 9,967 of its 17,613 values are
greater than 1, reaching 1.1300, and the column *decreases* as the nominal p-value
rises. Neither is possible for a Benjamini–Hochberg adjusted p-value.

![The published fdr_synth column against both stages of DrugZ's calculation](figures/fig_media4_fdr.png)

*The published column plotted against each of the two stages of DrugZ's FDR calculation, computed from our own run of the same screen. It lies on the first, not the second. The shaded band holds values above 1, which an adjusted p-value cannot take.*

The DrugZ source computes its FDR in two lines: first the ratio *n·p/rank*, then the
reverse cumulative minimum that makes the result monotone and bounded by 1. The published
column matches the **first** line: correlation 0.999602 against our reconstruction of it,
median absolute difference 0.00109, against 0.883448 for the properly
adjusted column.

**Nothing in the paper's conclusions depends on this.** 41 genes are called at
0.05 under the published column and 41 under the corrected one — the same set.

What the column was meant to be is not something this reproduction can settle. DrugZ
reports each gene twice, once in the sensitising direction and once in the suppressing
direction, and names the two sets of columns `_synth` and `_supp`; `fdr_synth` is the
sensitising one, which is the direction this screen is about. Whether the authors intended
the finished adjusted value and exported the wrong column, or intended the ratio itself,
only they can say. It is noted here because a reader ranking that column will otherwise
expect it to behave like an adjusted p-value, and it does not.

### 6.5 The same partners in the DepMap cell lines

The paper's claim 6 is that some partners found in the isogenic pairs are also visible in
independent tumour cell lines and many are not. Following the Methods — a Wilcoxon
rank-sum test of Chronos scores across all genes between the test and control groups,
adjusted by Benjamini–Hochberg — this is how the partners the paper names come out:

| Driver | Partner | ΔChronos | Adjusted p | Test cell lines |
|---|---|---:|---:|---:|
| chromosome 18q | `VPS4A` | -0.193 | 6 × 10⁻²³ | 213 |
| KEAP1 | `NFE2L2` | -0.512 | 1 × 10⁻⁹ | 39 |
| ARID1A | `ARID1B` | -0.473 | 4 × 10⁻⁷ | 26 |
| FBXW7 | `PKMYT1` | -0.235 | 0.0785 | 42 |
| CCNE1 | `PKMYT1` | -0.340 | 0.338 | 19 |
| STK11 | `MARK2` | -0.124 | 0.364 | 42 |
| CDK12 | `CDK13` | -0.208 | 1 | 5 |
| CCNE1 | `UBE2S` | -0.008 | 0.634 | 19 |
| ARID1A | `GFPT1` | +0.039 | 0.976 | 26 |
| CCNE1 | `UBE2C` | +0.110 | 0.908 | 19 |

A negative ΔChronos means the gene is more essential in the test group than in the control
group — more essential in the cell lines that carry the driver alteration — which is what a
synthetic lethal partner should look like.

Read against the paper, the two halves of its claim come out differently. The interactions
it reports as **unique to the isogenic screens** behave exactly as it says: GFPT1 for
ARID1A, MARK2 for STK11, UBE2C and UBE2S for CCNE1 are all far from significance here, and
two of them point the wrong way. Of the interactions it reports as **shared with DepMap**,
three are strongly confirmed — ARID1A–ARID1B, KEAP1–NFE2L2 and chromosome 18q–VPS4A — while
FBXW7–PKMYT1 falls just short, and CDK12–CDK13 and CCNE1–PKMYT1 are well short, at this
threshold and on these groups. The last two are among the drivers with the fewest test
cell lines, which is the limitation described below rather than a contradiction of the
paper.

Applying the same test to the top 20 hits of every driver gives 280 gene–driver pairs,
of which **3** are confirmed under genome-wide Benjamini–Hochberg adjustment (~17,900
tests per driver). On the exact same Wilcoxon p-values, narrowing the multiple-testing
family to all 280 queried pairs pooled confirms **6**, and adjusting each driver's 20
candidates separately confirms **10** (at the cost of inflating global null family-wise
error across 14 independent 5% procedures to ~51%):

![Same Wilcoxon p-values across three multiple-testing families: 3 vs. 6 vs. 10 pairs confirmed](figures/fig_fdr_scopes.png)

*The same 280 top-20 gene–driver pairs and identical Wilcoxon p-values evaluated under
three Benjamini–Hochberg multiple-testing families (`steps/12_isogenic_vs_depmap.py`).
Even under the most lenient scope, the large majority of isogenic hits do not reach
significance in DepMap.*

The pairs come from 14 of the 15 drivers: no DepMap
cell line carries an oncogenic SRSF2 mutation, which the paper notes as well. Two things
limit what that count can mean. 2 of the 280 genes carry no DepMap score
at all, so they can be neither confirmed nor refuted — our observation, not the paper's.
And a driver whose test group holds only a handful of cell lines (CDK12, IDH1,
with 5) has very little power to show anything, however real the dependency.
The paper's own account of the absences is a lower signal-to-noise ratio and a higher
false-negative rate in DepMap, and its Limitations add that screens in cultured cells can
give false positives as well as false negatives.

### 6.6 Our cell-line groups differ from the authors' for some drivers

The test and control groups are rebuilt from the criteria stated in Supplementary
Table 2 (`media-3.xlsx`) rather than copied from its cell-line lists, so that the grouping
is reproducible from the criteria. For 5 of the 14 drivers the rebuilt test group is
exactly theirs; for the rest it is not. Every driver is below, the most divergent first,
with the exact matches marked:

| Driver | Our test group | Theirs | In both | Only ours | Only theirs |
|---|---:|---:|---:|---:|---:|
| KEAP1 | 16 | 39 | 16 | 0 | 23 |
| TET2 | 10 | 13 | 9 | 1 | 4 |
| SF3B1 | 4 | 6 | 4 | 0 | 2 |
| STK11 | 54 | 42 | 40 | 14 | 2 |
| IDH1 | 4 | 5 | 4 | 0 | 1 |
| Chr18q (SMAD4) | 185 | 213 | 178 | 7 | 35 |
| Chr13q (RB1) | 111 | 125 | 109 | 2 | 16 |
| KMT2D | 67 | 59 | 59 | 8 | 0 |
| ARID1A | 29 | 26 | 26 | 3 | 0 |
| CCNE1 — identical | 19 | 19 | 19 | 0 | 0 |
| CDK12 — identical | 5 | 5 | 5 | 0 | 0 |
| DNMT3A — identical | 13 | 13 | 13 | 0 | 0 |
| FBXW7 — identical | 42 | 42 | 42 | 0 | 0 |
| U2AF1 — identical | 29 | 29 | 29 | 0 | 0 |

KEAP1 differs most: every cell line we select is one of theirs, but they include 23
further lines that the stated criteria, applied to the DepMap 24Q2 mutation table, do not
select. Checking the 25 *KEAP1* mutations in those 23 author-only lines directly against
OncoKB (`steps/09_depmap_groups.py`) shows that only 1 (`R135L`) is curated as
loss-of-function while 24 of 25 carry "Unknown Oncogenic Effect" — meaning 22 of the
authors' 39 KEAP1 test lines fail their own stated criteria even with OncoKB access,
pointing to an unstated classification rule. Because this is a difference in which cells
are compared and not in the arithmetic, it changes the result: with their groups the KEAP1
comparison calls 24 genes significant, with ours 2. Step 11 repeats the whole comparison under both groupings so the effect of the
choice is visible rather than assumed; the per-cell-line differences are in
`results/depmap_groups/`.

### 6.7 What the primer covariate costs the drug comparison

Section 4 reports that the base-editing fold changes reproduce only once the PCR2 forward
primer is modelled, and that the grouping had to be inferred because the deposit does not
record it. Both halves of that deserve spelling out.

**What the primer has to do with it.** Guide counts are read out by amplifying the guide
region in two rounds of the polymerase chain reaction (PCR). The forward primer of the
second round differs between batches of samples, and a given primer amplifies some guides
slightly better than others. That bias is a property of the primer, not of the biology, and
every sample amplified with the same primer carries the same pattern of it. Modelling the
primer as a covariate means telling the model to attribute that shared pattern to the
primer, so that what is left to compare between the treated samples and the controls — cells
given only dimethyl sulfoxide (DMSO), the solvent the drug is dissolved in — is not
contaminated by it.
Leave it out and the fold changes come out visibly wrong: r = 0.84 against the
published table, rather than 1.000000.

**How the grouping is recovered without being told.** Because the bias is shared, it
cancels when two samples amplified with the same primer are divided by each other, and does
not cancel when they were amplified with different ones. Measuring, for each pair of
samples, how much their guide-by-guide log₂ ratios scatter therefore separates the batches:
over the 3,941 guides counted in every sample, that scatter is at most
0.122 within a group and at least 0.189 between groups. The gap
between those two figures is what makes the grouping a reading of the data rather than a
judgement call. Clustering on that distance gives three groups:

| Primer group | Samples | Treatment arms present |
|---|---|---|
| `P1` | DMSO T0, DMSO T18A | DMSO only |
| `P2` | DMSO T18B, DMSO T18C, lunresertib T18A | both arms |
| `P3` | lunresertib T18B, lunresertib T18C | lunresertib only |

*From `results/baseediting/D0_primer_groups.csv`, written by step 16.*

`P1` and `P3` each contain one arm only, so neither can tell a primer effect apart
from a treatment effect. Once primer is in the model, the drug comparison is therefore
carried by `P2` alone — 1 treated sample against
2 controls. Taking just those samples and dividing directly, without any
model, reproduces the published fold changes at r = 0.99999629 over the
182 guides, which is what one would expect if that contrast is what the
published numbers rest on.

This says nothing against the FBXW7–PKMYT1 result, which the paper supports with the
isogenic screen, the drug screen and laboratory validation besides this one model. It
bears on this analysis alone: the published guide-level effects are reproducible, but
within the adjusted model they come from a single treated sample, so they carry no
replication of the treated arm. A reader weighing how much this screen adds on its own
needs that, and it is not visible in the published table.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 7. Running it, and how a run proves it is a run

### Settings

`settings.yaml` holds everything that changes between machines and between runs: the
cluster account, the notification address, where scratch lives, the BAGEL2 seed, the
number of top hits a "top N" means, and the names of the non-targeting controls. Nothing
is hard-coded in a step, and the job files carry the placeholders `<ACCOUNT>` and
`<ADDRESS>` rather than anyone's real values — `jobs/submit.sh` supplies those at
submission from the settings.

Put your own account and address in **`settings.local.yaml`**, which has the same format,
is read first and is not part of the repository. `settings.sh` reads both and refuses to
continue if a required value is missing or still holds the sample value from
`settings.yaml` — it returns a failure rather than printing one, so a caller cannot
proceed on a broken configuration. `settings.local.sh` does the same for shell-only
settings, such as where prebuilt software environments live on one machine.

### Why a run has an identity

The hardest thing to detect in a pipeline is not a crash but a **stale success**: a
complete, well-formed set of results left over from an earlier run, which every structural
check passes because there is nothing wrong with it except that it is old.

No row count, column check, file count or timestamp distinguishes that from a fresh run,
and a content hash proves only that a file is internally consistent, not that this
execution produced it. So the identity comes from outside the outputs: `jobs/submit.sh`
mints a run id at submission and passes it to every stage. Each screen records that id
when it finishes, along with the hash of the input it consumed, the seed, the parameter in
section 6.1, and the hashes of the files it produced. The downstream job is **told** the
expected id at submission — not allowed to read it back from the outputs it is judging —
and refuses to start unless every screen matches.

### The checks, and why they are themselves tested

The workflow ends by comparing its own numbers with the authors'. A comparison that cannot
fail is worse than no comparison, because it looks like evidence.

| Check | What it compares, and what it refuses to pass |
|---|---|
| `compare_isogenic_to_authors.py` | against `media-1.xlsx`, screen by screen. For CCA it requires every published gene to be present, no non-finite score, equality on the genes carrying signal and the same top 50 hits. For ΔBAGEL2, which the seed makes irreproducible, it requires only a correlation above a floor derived from the seed-to-seed spread |
| `compare_chemogenomic_to_authors.py` | our CCA, normZ and sumZ against `media-4.xlsx`, on the genes both carry, to the precision at which that table is published. The authors publish sumZ as its additive inverse, so it is negated before comparison |
| `steps/16_deseq2.R` | our base-editing DESeq2 log₂ fold changes against `media-5.xlsx` across all 182 published guides, enforcing r ≥ 0.999 |
| `verify_inputs.py` | all 17 Mendeley SHA-256 checksums, 4 DepMap MD5 checksums, presence of all 9 bioRxiv supplements, and sheet structure of the 4 used supplements (`media-1`, `media-3`, `media-4`, `media-5`) |
| `lint_paths.sh` | that no step holds a hard-coded path, and that every step is run by a job |
| step 17 | that each gene the paper names is present in the screen it belongs to, and reports its rank |
| the run identifier | that every result the final stage reads came from this run, and that no output changed after it was recorded |

Every one of these checks is itself tested, and a reader can run that test. A check that
never goes red looks exactly like a check that works, so `tests/run_damage_tests.sh` settles
the question: it makes a temporary copy of `results/`, spoils one file in the copy, and
requires the matching check to exit non-zero on it — while the same check must exit zero on
an undamaged copy of the same data. The undamaged run is the half that is easy to forget: a
check that fails for an unrelated reason, a missing file or a wrong path, would otherwise
pass for a check that does its job. There are 6 cases — altered score, truncated table, shifted normZ, deleted claim gene, wrong run identifier, edited prepared input —
each aimed at a different check.

Nothing is spoiled outside those temporary copies. They are deleted when the script ends,
and the script records every file under `results/` before and after itself and fails if one
of them changed, so the promise that it leaves your results alone is enforced rather than
asserted.

```
bash tests/run_damage_tests.sh
```

One thing to expect when re-running: the per-gene tables come out byte for byte the same,
but the comparison summaries need not. Their correlation columns can differ in the last
digits of double precision from one machine to another, because the order in which
floating-point sums are accumulated depends on the processor and on the numerical library.
A difference confined to those final digits is the arithmetic, not a failure to reproduce.

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 8. The repository, folder by folder

| Folder | What is in it |
|---|---|
| `jobs/` | five job files — the four core stages plus optional `05_seed_stability.sbatch` — alongside `provenance.py` and `submit.sh`, which supplies the account and address and gives the run its identifier |
| `steps/` | the numbered analysis steps (`01`–`02`, `04`–`18`, plus `_paths.py` and `lesion_categories.py`), each writing into its own folder under `results/` |
| `checks/` | the comparisons against the authors' published tables (section 4), `lint_paths.sh`, and three release-audit utilities (`compare_to_original.py`, `full_comparison.py`, `gzip_check.py`) used against an external `ORIGINAL_ANALYSIS` reference tree |
| `input/` | the fetch and verify scripts and the checksum manifests; the data itself is downloaded |
| `envs/` | the software recipe and the version lock files |
| `figures/` | the rendered figures (`.png` and `.svg`) embedded in this document |
| `scripts/` | the scripts that draw the workflow and result figures (`make_workflow_figure.py`, `make_result_figures.py`) |
| `tests/` | the damage tests: each one spoils a copy of a result and requires the matching check to notice |
| `results/` | everything the workflow computes, one folder per step |
| `logs/` | one folder per job, holding the script that ran and each step's output |

<details>
<summary>The tree as it stands, from <code>tree -L 2</code></summary>

```
.
├── checks
│   ├── compare_chemogenomic_to_authors.py
│   ├── compare_isogenic_to_authors.py
│   ├── compare_to_original.py
│   ├── full_comparison.py
│   ├── gzip_check.py
│   └── lint_paths.sh
├── envs
│   ├── lockfiles
│   └── make_environments.sh
├── figures
│   ├── fig_bagel2_agreement.png
│   ├── fig_bagel2_agreement.svg
│   ├── fig_fdr_scopes.png
│   ├── fig_fdr_scopes.svg
│   ├── fig_media4_fdr.png
│   ├── fig_media4_fdr.svg
│   ├── fig_workflow.png
│   └── fig_workflow.svg
├── input
│   ├── manifests
│   ├── fetch_data.sh
│   ├── verify_inputs.py
│   └── verify_inputs.sh
├── jobs
│   ├── 00_prepare.sbatch
│   ├── 01_fetch_and_verify.sbatch
│   ├── 03_isogenic_array.sbatch
│   ├── 04_downstream.sbatch
│   ├── 05_seed_stability.sbatch
│   ├── provenance.py
│   └── submit.sh
├── scripts
│   ├── make_result_figures.py
│   └── make_workflow_figure.py
├── steps
│   ├── 01_prepare_isogenic.py
│   ├── 02_prepare_chemogenomic.py
│   ├── 04_screen_qc.py
│   ├── 05_hit_tables.py
│   ├── 06_recurrence.py
│   ├── 07_control_artefact.py
│   ├── 08_densities.py
│   ├── 09_depmap_groups.py
│   ├── 10_chronos.py
│   ├── 11_concordance.py
│   ├── 12_isogenic_vs_depmap.py
│   ├── 13_depmap_power.py
│   ├── 14_chemogenomic.sh
│   ├── 15_stage_baseediting.py
│   ├── 16_deseq2.R
│   ├── 17_claim_check.py
│   ├── 18_seed_stability.py
│   ├── _paths.py
│   └── lesion_categories.py
├── tests
│   └── run_damage_tests.sh
├── CITATION.cff
├── LICENSE
├── README.html
├── README.md
├── settings.local.yaml.example
├── settings.sh
└── settings.yaml
```

`logs/`, `results/` and the data folders under `input/` are left out above: they are
created by running the workflow, and listing their contents would bury the code. The
settings files are described in section 7.

</details>

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

## 9. References

- Desjardins J, Bowlan J, *et al.* (2026). CRISPR-enabled genetic screens identify
  synthetic lethal targets across frequently altered cancer drivers. *bioRxiv*.
  [doi:10.64898/2026.01.25.701589](https://doi.org/10.64898/2026.01.25.701589)
- The deposited sgRNA read counts.
  [doi:10.17632/k6wm46g4tw.1](https://doi.org/10.17632/k6wm46g4tw.1)
- DepMap Public 24Q2. Broad Institute. Released through figshare and reachable from
  [depmap.org/portal/data_page](https://depmap.org/portal/data_page/?tab=allData). The four
  tables this workflow uses (`CRISPRGeneEffect.csv`, `OmicsSomaticMutations.csv`,
  `OmicsCNGene.csv`, `Model.csv`) are downloaded from
  `https://ndownloader.figshare.com/files/<id>`; the file ids and the MD5 checksum of each
  are recorded in `input/manifests/depmap_24Q2_figshare_ids.txt` and
  `input/manifests/depmap_24Q2_md5.txt`, so the exact files can be fetched again.
- Hart T, *et al.* (2017). Evaluation and design of genome-wide CRISPR/SpCas9 knockout
  screens. *G3 Genes|Genomes|Genetics* 7(8):2719–2727.
  [doi:10.1534/g3.117.041277](https://doi.org/10.1534/g3.117.041277). The TKOv3 library
  used by all 15 isogenic screens and the chemogenomic screen; the base-editing screen
  uses a custom library tiling *FBXW7* instead.
- Adam S, Rossi SE, Moatti N, *et al.* (2021). The CIP2A–TOPBP1 axis safeguards chromosome
  stability and is a synthetic lethal target for BRCA-mutated cancer. *Nature Cancer*
  2(12):1357–1371.
  [doi:10.1038/s43018-021-00266-w](https://doi.org/10.1038/s43018-021-00266-w). This is
  what the paper cites for CRISPR Count Analysis (CCA), one of its two scoring methods;
  the tool itself is distributed as C++17 source at
  [github.com/tohsumi-repare/cca](https://github.com/tohsumi-repare/cca) (pinned at commit
  `e7769c4`).
- Kim E, Hart T (2021). Improved analysis of CRISPR fitness screens and reduced off-target
  effects with the BAGEL2 gene essentiality classifier. *Genome Medicine* 13:2.
  [doi:10.1186/s13073-020-00809-3](https://doi.org/10.1186/s13073-020-00809-3)
- Colic M, *et al.* (2019). Identifying chemogenetic interactions from CRISPR screens with
  drugZ. *Genome Medicine* 11:52.
  [doi:10.1186/s13073-019-0665-3](https://doi.org/10.1186/s13073-019-0665-3)
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion
  for RNA-seq data with DESeq2. *Genome Biology* 15:550.
  [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
- Dempster JM, *et al.* (2021). Chronos: a cell population dynamics model of CRISPR
  experiments that improves inference of gene fitness effects. *Genome Biology* 22:343.
  [doi:10.1186/s13059-021-02540-7](https://doi.org/10.1186/s13059-021-02540-7)
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and
  powerful approach to multiple testing. *Journal of the Royal Statistical Society Series
  B: Statistical Methodology* 57(1):289–300.
  [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

*Every measured number in this document is read from a file by the external rendering
script used to prepare the release report, not typed: the release run's outputs under `results/`, which now include the seed-stability
tables of section 6.2, the authors' deposited workbooks, and — for the capped-parameter
figures of section 6.1 — a separate run kept outside this repository. What is written by hand is the prose, the descriptions of the paper, and
the figures quoted from the paper itself. This document records one run and is not
regenerated by the workflow: a reader who runs it gets their own files under `results/`,
to compare against the numbers here rather than to replace them.*
