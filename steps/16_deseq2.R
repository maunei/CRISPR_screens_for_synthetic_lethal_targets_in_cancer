# D1 - DESeq2 on the base-editing screen.
#
# The design is ~ primer + condition, and the primer grouping is derived from the counts
# rather than read from the deposit, which does not record which PCR2 forward primer each
# sample used. A PCR2 primer imposes a guide-specific amplification bias shared by every
# sample amplified with it, so that bias cancels within a group and not between groups:
# the spread of log2(normalised_i / normalised_j) is therefore small within a group and
# large across, and clustering that distance recovers the groups. On these data the split
# is unambiguous - within-group spread 0.096-0.122, between-group 0.189-0.274 - and gives
#   P_a: DMSO T0, DMSO T18A        P_b: DMSO T18B, DMSO T18C, lunresertib T18A
#   P_c: lunresertib T18B, lunresertib T18C
#
# Earlier versions of this step used the replicate letter as a stand-in and concluded the
# fold changes could not be reproduced (r = 0.836-0.840). The replicate letter cuts across
# the primer groups, which is why adding it made the agreement slightly worse. With the
# derived grouping, log2FoldChange reproduces media-5 at r = 1.000000 (max|diff| 0.0015).
#
# A note on what this exposes in the screen itself: P_a occurs only in DMSO and P_c only in
# lunresertib, so both are collinear with condition and the treatment effect is estimable
# from P_b alone - one treated sample (lunresertib T18A) against two controls (DMSO T18B, C).
# Direct log2(lun_T18A / mean(DMSO_T18B,C)) is computed at the end of this step and written
# to D2_direct_contrast_vs_media5.csv, with the grouping in D0_primer_groups.csv, so that the
# report quotes files rather than numbers typed by hand. The published effect sizes therefore
# carry no treated-arm replication.
#
# An earlier header justified the 7-sample object by media-5's baseMean implying a mean over
# "6.92 samples". That argument was circular: the sum of m normalised samples over the mean of
# any K normalised samples is about m whatever K is. The real evidence that T0 entered the
# object is that baseMean agreement improves from r = 0.998830 to r = 0.999763 when T0 is
# included, since guides depleted by T18 are more abundant at T0.

suppressMessages(library(DESeq2))
RESULTS <- Sys.getenv("RESULTS")
if (RESULTS == "") stop("RESULTS is not set: source settings.sh before running this step")
dir <- file.path(RESULTS, "baseediting")

cnt <- as.matrix(read.csv(file.path(dir, "counts_wide.csv"), row.names = 1, check.names = FALSE))
mode(cnt) <- "integer"
m5 <- read.csv(file.path(dir, "media5_targets.csv"), check.names = FALSE)
cat("counts:", nrow(cnt), "guides x", ncol(cnt), "samples\n\n")

# --- primer groups from the counts (see header) -----------------------------------------
full <- cnt[apply(cnt > 0, 1, all), , drop = FALSE]
lg   <- log(full)
sf   <- exp(apply(lg - rowMeans(lg), 2, median))
L2   <- log2(sweep(full, 2, sf, "/"))
n    <- ncol(L2)
D    <- matrix(0, n, n, dimnames = list(colnames(L2), colnames(L2)))
for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) D[i, j] <- sd(L2[, i] - L2[, j])
grp <- cutree(hclust(as.dist(D), method = "average"), k = 3)
within  <- max(D[outer(grp, grp, "==") & D > 0]); between <- min(D[outer(grp, grp, "!=")])
cat(sprintf("primer grouping from %d complete guides: within <= %.4f, between >= %.4f\n",
            nrow(full), within, between))
if (!(within < between)) stop("primer groups do not separate: within ", within, " >= between ", between)
write.csv(data.frame(complete_guides = nrow(full), within_max = within, between_min = between),
          file.path(dir, "D0_primer_separation.csv"), row.names = FALSE)

arm <- ifelse(grepl("lunresertib", colnames(cnt)), "lunresertib_T18",
       ifelse(grepl("T0", colnames(cnt)), "DMSO_T0", "DMSO_T18"))
cd <- data.frame(condition = factor(arm, levels = c("DMSO_T18", "lunresertib_T18", "DMSO_T0")),
                 primer = factor(paste0("P", grp)), row.names = colnames(cnt))
print(cd); cat("\n")

cmp <- function(res, label, out = NULL) {
  d <- merge(data.frame(sgRNA = rownames(res), bm = res$baseMean, l2 = res$log2FoldChange,
                        se = res$lfcSE, st = res$stat, pv = res$pvalue, padj = res$padj),
             m5, by = "sgRNA")
  d <- d[complete.cases(d$bm, d$l2, d$`DESeq2 baseMean`, d$`DESeq2 log2FoldChange`), ]
  cat(sprintf("%-30s n=%3d | baseMean r=%.6f | log2FC r=%.6f max|d|=%.4f | stat r=%.6f\n",
              label, nrow(d), cor(d$bm, d$`DESeq2 baseMean`),
              cor(d$l2, d$`DESeq2 log2FoldChange`),
              max(abs(d$l2 - d$`DESeq2 log2FoldChange`)), cor(d$st, d$`DESeq2 stat`)))
  if (!is.null(out)) write.csv(d, file.path(dir, out), row.names = FALSE)
  invisible(d)
}
fit <- function(keep, f, label, out = NULL) {
  cdk <- droplevels(cd[keep, , drop = FALSE])
  dds <- DESeq(DESeqDataSetFromMatrix(cnt[, keep], cdk, as.formula(f)), quiet = TRUE)
  cmp(results(dds, contrast = c("condition", "lunresertib_T18", "DMSO_T18")), label, out)
}

cat("=== 7-sample object (T0 included), contrast lunresertib_T18 vs DMSO_T18\n")
# Both fits are saved, not just the adjusted one. ~ condition is the result without the
# inferred covariate: it is what the data give before a batch factor reconstructed from
# the counts is introduced, and the difference between the two (r = 0.84 against
# r = 1.000000) is itself half the finding. Reporting only the adjusted fit would present
# an inference as an observation.
fit(rep(TRUE, ncol(cnt)), "~ condition", "7s  ~ condition", out = "D1_unadjusted_vs_media5.csv")
d <- fit(rep(TRUE, ncol(cnt)), "~ primer + condition", "7s  ~ primer + condition",
         out = "D1_primer_design_vs_media5.csv")
cat("\n=== 6-sample object (T18 only)\n")
k6 <- arm != "DMSO_T0"
fit(k6, "~ condition", "6s  ~ condition")
fit(k6, "~ primer + condition", "6s  ~ primer + condition")

r <- cor(d$l2, d$`DESeq2 log2FoldChange`)
cat(sprintf("\nlog2FoldChange agreement under the derived primer design: r = %.6f\n", r))
if (r < 0.999) stop("primer design no longer reproduces media-5 (r = ", round(r, 6), ")")

# --- what the primer covariate costs the drug contrast ----------------------------------
# One group is DMSO-only and another lunresertib-only, so both are collinear with condition
# and the treatment effect is estimable only inside the one group that holds both arms: a
# single treated sample against two controls. Written out rather than left in a comment.
write.csv(data.frame(sample = rownames(cd), condition = as.character(cd$condition),
                     primer = as.character(cd$primer), row.names = NULL),
          file.path(dir, "D0_primer_groups.csv"), row.names = FALSE)

nrm <- sweep(cnt, 2, sf, "/")
lun <- grep("lunresertib T18A", colnames(nrm), fixed = TRUE)
ctl <- grep("DMSO T18B|DMSO T18C", colnames(nrm))
if (length(lun) != 1 || length(ctl) != 2) stop("cannot identify the shared-primer samples")
dir_l2 <- log2(nrm[, lun] / rowMeans(nrm[, ctl, drop = FALSE]))
dd <- merge(data.frame(sgRNA = rownames(nrm), direct = dir_l2), m5, by = "sgRNA")
dd <- dd[is.finite(dd$direct) & is.finite(dd$`DESeq2 log2FoldChange`), ]
r_direct <- cor(dd$direct, dd$`DESeq2 log2FoldChange`)
cat(sprintf("direct contrast, lunresertib T18A vs DMSO T18B and T18C: n = %d, r = %.8f\n",
            nrow(dd), r_direct))
write.csv(data.frame(n_guides = nrow(dd), r = r_direct),
          file.path(dir, "D2_direct_contrast_vs_media5.csv"), row.names = FALSE)
