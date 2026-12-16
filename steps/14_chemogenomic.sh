#!/bin/bash
# Fail at the point of failure. Before this was added, DrugZ errored, the script
# printed "genes: -1" and carried on, and the step was recorded as ok
# (14 Dec 2026, replicate run).
set -euo pipefail
source "${WORKFLOW:?set by settings.sh}/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
# C1 (DrugZ) and C2 (CCA) on the COL-hTERT PKMYT1-inhibitor screen, run inside
# the workflow independently of the setup-phase work. Inputs come from step 01/02,
# so the gene-symbol repair (P1) is already applied.
set -u
E="$ENVS"; T="$TOOLS"
PREP="$RESULTS/prepared"
OUT="$RESULTS/chemogenomic"
mkdir -p "$OUT/drugz" "$OUT/cca"
export PATH="$T/cca/bin:$E/r/bin:$PATH"
unset PYTHONPATH

echo "[$(date)] C1 DrugZ"
$E/py21/bin/python $T/drugz/drugz.py \
  -i $PREP/counts_tsv/COLhTERT.tsv \
  -o $OUT/drugz/drugz_colhtert.txt \
  -c CG1_TKOv3_COLhTERT_DMSO_WT_0_T18A,CG1_TKOv3_COLhTERT_DMSO_WT_0_T18B \
  -x CG1_TKOv3_COLhTERT_PKMYT1i_WT_0_T18A,CG1_TKOv3_COLhTERT_PKMYT1i_WT_0_T18B \
  2>&1 | tail -2
dz="$OUT/drugz/drugz_colhtert.txt"
[ -s "$dz" ] || { echo "FATAL: DrugZ wrote no output ($dz)" >&2; exit 1; }
n=$(( $(wc -l < "$dz") - 1 ))
[ "$n" -gt 1000 ] || { echo "FATAL: DrugZ produced $n genes; expected ~18000" >&2; exit 1; }
echo "   genes: $n"

echo "[$(date)] C2 CCA (chemogenomic mode, paired)"
rm -rf $OUT/cca; mkdir -p $OUT/cca; cd $OUT/cca
cp $PREP/cca_inputs/CG1.txt $PREP/cca_inputs/CG1.repmap .
D=$T/cca/data; R=$T/cca/src/Projects/Repare
crisprCountsAnalysis AT_HOME=false COUNTS=CG1.txt REPMAP=CG1.repmap OUT_MAX=CG1 \
  CHEMO=true CHEMO_PAIRED=true \
  ESS=$D/essential_genes/CEGv2.txt NONESS=$D/essential_genes/NEGv1.txt \
  ESS_RIBO=$D/essential_genes/RIBO.txt TSG_FILE=$D/TSG/TSG.tsv \
  ENSEMBL_PARALOGS=$D/Ensembl/human_paralogs_list.tsv \
  UNIPROT=$D/Uniprot/uniprot-human-gene-function-go.txt \
  POSITIVE_DIR=$D/positive_controls \
  CORRELATION_R=$R/cca_sgrna_gene_correl.R INITQC=$R/ccaInitQc.R \
  EVAL_KILLING=$R/ccaBetaDistrKill.R FC_KILLING=$R/ccaFcKill.R \
  EVAL_BETA=$R/ccaBetaDistrEval.R EVAL_BETA_Z=$R/ccaBetaDistrEvalZscores.R \
  EVAL_PR=$R/ccaPrPlots.R > $OUT/cca_run.log 2>&1
echo "   CCA exit: $?   Error lines: $(grep -c '^Error!' $OUT/cca_run.log)"
echo "[$(date)] done"
