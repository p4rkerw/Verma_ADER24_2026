# Dclk1 isoforms in PacBio long-read kidney RNA: ADER24 (adenine CKD, 12 rats) vs RAGE24 (Wistar controls, 24 males aged 16-82 wk).
# Input: IsoQuant (default run) discovered_transcript_grouped_counts.tsv (copied from Z:/ADER24/long_read/data/IsoQuant/RAGE24_ADER24),
#        tx2gene.tsv (transcript lines of the IsoQuant extended annotation), sample_meta.csv (colData of the collaborators' DESeq2 object).
# Normalisation: edgeR TMM on transcripts with CPM >= 1 in >= 6 samples (Dclk1 transcripts always kept).
# Contrasts (limma-voom with sample weights, transcript level; sex as covariate where both sexes are present):
#   main     ADER24 vs RAGE24 young (16 + 30 wk; age-matched to ADER24 19-27 wk)        ~ group + sex
#   males    ADER24 males vs RAGE24 young (males only)                                  ~ group
#   all      ADER24 vs all RAGE24                                                       ~ group + sex
#   age      within RAGE24, log2(age) trend                                             ~ log2(age)
#   diet     within ADER24, 0.5% 2 mo vs 0.25% 4 mo                                     ~ diet + sex
#   main_IRadj  as main, + log(library intron-retention fraction)                         ~ group + sex + log(frac_IR)
# Isoform usage (fraction of Dclk1 reads): quasi-binomial GLM of isoform counts vs other Dclk1 counts, same designs.
# Outputs: results/dclk1_isoform_expression.csv (CPM per sample), dclk1_usage.csv, dclk1_tests.csv, all-transcript limma tables
#          (results/de_<contrast>.csv.gz), figures/dclk1_*.pdf; data/logcpm.rds for the correlation step.
suppressMessages({ .libPaths(c("/work/Rlib_extra", .libPaths())); library(edgeR); library(limma); library(ggplot2); library(data.table) })
setwd("/work/ader24_longread")
cnt <- fread("data/RAGE24_ADER24.discovered_transcript_grouped_counts.tsv"); ids <- cnt[[1]]; cnt <- as.matrix(cnt[, -1]); rownames(cnt) <- ids
t2g <- fread("data/tx2gene.tsv", header = FALSE, col.names = c("tx", "gene", "chr", "start", "end", "strand")); t2g <- unique(t2g, by = "tx")
meta <- fread("data/sample_meta.csv"); meta <- meta[match(colnames(cnt), meta$sample_col)]
stopifnot(all(meta$sample_col == colnames(cnt)))
meta[, group := ifelse(study == "ADER24", "ADER24", ifelse(age_wks <= 30, "RAGE24_young", "RAGE24_old"))]
meta[, diet := ifelse(study == "ADER24", ifelse(grepl("0.5%", treatment), "0.5pct_2mo", "0.25pct_4mo"), NA)]
meta[, short := paste0(substr(study, 1, 1), "_", rat_id)]
# library-level intron retention (fraction of reads on IsoQuant intron-retention models; SQANTI-like subcategory) - a technical/RNA-prep
# axis that drives the novel intron-terminating Dclk1 isoform (3 of the 4 low ADER24 rats share SMRT cell EA281482 with ~1/3 the usual IR)
sq <- fread("data/RAGE24_ADER24.novel_vs_known.SQANTI-like.tsv"); irtx <- sq[grepl("intron_retention", subcategory), `#isoform`]
meta[, frac_IR := colSums(cnt[rownames(cnt) %in% irtx, ]) / colSums(cnt)]; meta[, lIR := log(frac_IR)]
gene <- t2g$gene[match(rownames(cnt), t2g$tx)]; gene[is.na(gene)] <- rownames(cnt)[is.na(gene)]
dtx <- rownames(cnt)[gene == "Dclk1"]
cat("Dclk1 transcripts:", dtx, "\n")
keep <- rowSums(cpm(cnt) >= 1) >= 6 | rownames(cnt) %in% dtx
y <- DGEList(cnt[keep, ], genes = data.frame(tx = rownames(cnt)[keep], gene = gene[keep])); y <- calcNormFactors(y)
cat("transcripts kept:", nrow(y), "of", nrow(cnt), "\n")
lc <- cpm(y, log = TRUE, prior.count = 2); saveRDS(list(logcpm = lc, genes = y$genes, meta = meta), "data/logcpm.rds")  # meta includes frac_IR
# Dclk1 per-sample table
dc <- cnt[dtx, , drop = FALSE]; lib <- y$samples$lib.size * y$samples$norm.factors
dcpm <- t(t(dc) / lib * 1e6); tot <- colSums(dc)
lab <- c("XM_039103257.2" = "alpha-DCX (no kinase), XM_039103257", "XM_039103255.2" = "beta-kinase (DCLK1-S), XM_039103255",
         "transcript91448.NC_086020.1.nic" = "novel alpha 5' truncated, intron-3 terminating (tx91448)")
long <- rbindlist(lapply(dtx, function(t) data.table(sample = colnames(cnt), tx = t, label = lab[t], count = dc[t, ], cpm = dcpm[t, ], usage = dc[t, ] / pmax(tot, 1))))
long <- merge(long, meta[, .(sample = sample_col, short, study, group, sex, age_wks, diet, frac_IR)], by = "sample")
long <- rbind(long, long[, .(tx = "Dclk1_total", label = "Dclk1 gene total", count = sum(count), cpm = sum(cpm), usage = 1), by = .(sample, short, study, group, sex, age_wks, diet, frac_IR)], fill = TRUE)
fwrite(long, "results/dclk1_isoform_expression.csv")
# limma-voom contrasts on all transcripts
run <- function(name, sel, design_fun, coef) {
  m <- meta[sel]; yy <- y[, sel, keep.lib.sizes = TRUE]; X <- design_fun(m)
  yy <- yy[filterByExpr(yy, X) | rownames(yy) %in% dtx, , keep.lib.sizes = FALSE]; yy <- calcNormFactors(yy)
  v <- voomWithQualityWeights(yy, X); f <- eBayes(lmFit(v, X)); tt <- topTable(f, coef = coef, n = Inf, sort.by = "none")
  tt$contrast <- name; fwrite(tt[order(tt$P.Value), ], sprintf("results/de_%s.csv.gz", name)); tt
}
sel_main <- meta$group %in% c("ADER24", "RAGE24_young"); sel_all <- rep(TRUE, nrow(meta))
sel_m <- sel_main & meta$sex == "male"; sel_age <- meta$study == "RAGE24"; sel_diet <- meta$study == "ADER24"
R <- list(
  main = run("ADER24_vs_RAGE24young", sel_main, function(m) model.matrix(~ factor(group == "ADER24") + sex, m), 2),
  males = run("ADER24male_vs_RAGE24young", sel_m, function(m) model.matrix(~ factor(group == "ADER24"), m), 2),
  all = run("ADER24_vs_RAGE24all", sel_all, function(m) model.matrix(~ factor(study == "ADER24") + sex, m), 2),
  age = run("RAGE24_log2age", sel_age, function(m) model.matrix(~ log2(age_wks), m), 2),
  diet = run("ADER24_0.5pct2mo_vs_0.25pct4mo", sel_diet, function(m) model.matrix(~ factor(diet == "0.5pct_2mo") + sex, m), 2),
  main_IRadj = run("ADER24_vs_RAGE24young_IRadj", sel_main, function(m) model.matrix(~ factor(group == "ADER24") + sex + lIR, m), 2))
# gene-level total Dclk1 (sum of Dclk1 transcripts) as an extra row: voom on aggregated counts
gsum <- rowsum(cnt, gene)
runG <- function(name, sel, design_fun, coef) {
  yy <- DGEList(gsum[, sel]); X <- design_fun(meta[sel]); yy <- yy[filterByExpr(yy, X) | rownames(yy) == "Dclk1", , keep.lib.sizes = FALSE]; yy <- calcNormFactors(yy)
  f <- eBayes(lmFit(voomWithQualityWeights(yy, X), X)); tt <- topTable(f, coef = coef, n = Inf, sort.by = "none"); tt["Dclk1", ]
}
G <- list(main = runG("main", sel_main, function(m) model.matrix(~ factor(group == "ADER24") + sex, m), 2),
          males = runG("males", sel_m, function(m) model.matrix(~ factor(group == "ADER24"), m), 2),
          all = runG("all", sel_all, function(m) model.matrix(~ factor(study == "ADER24") + sex, m), 2),
          age = runG("age", sel_age, function(m) model.matrix(~ log2(age_wks), m), 2),
          diet = runG("diet", sel_diet, function(m) model.matrix(~ factor(diet == "0.5pct_2mo") + sex, m), 2),
          main_IRadj = runG("main_IRadj", sel_main, function(m) model.matrix(~ factor(group == "ADER24") + sex + lIR, m), 2))
# usage: quasi-binomial
use <- function(sel, fml) {
  rbindlist(lapply(dtx, function(t) {
    d <- data.table(meta[sel], k = dc[t, sel], n = tot[sel]); d <- d[n > 0]
    fit <- glm(update(fml, cbind(k, n - k) ~ .), family = quasibinomial, data = d); s <- summary(fit)$coefficients
    data.table(tx = t, log_odds = s[2, 1], se = s[2, 2], p = s[2, 4], mean_usage_ref = with(d, sum(k[x == 0]) / sum(n[x == 0])), mean_usage_test = with(d, sum(k[x == 1]) / sum(n[x == 1])))
  }))
}
U <- list(main = { meta[, x := as.integer(group == "ADER24")]; use(sel_main, ~ x + sex) },
          males = use(sel_m, ~ x), all = { meta[, x := as.integer(study == "ADER24")]; use(sel_all, ~ x + sex) },
          diet = { meta[, x := as.integer(diet == "0.5pct_2mo")]; use(sel_diet, ~ x + sex) },
          main_IRadj = { meta[, x := as.integer(group == "ADER24")]; use(sel_main, ~ x + sex + lIR) })
meta[, x := log2(age_wks)]
U$age <- rbindlist(lapply(dtx, function(t) { d <- data.table(meta[sel_age], k = dc[t, sel_age], n = tot[sel_age]); d <- d[n > 0]
  s <- summary(glm(cbind(k, n - k) ~ x, family = quasibinomial, data = d))$coefficients; data.table(tx = t, log_odds = s[2, 1], se = s[2, 2], p = s[2, 4], mean_usage_ref = NA, mean_usage_test = NA) }))
out <- rbindlist(lapply(names(R), function(n) {
  e <- R[[n]][dtx, c("logFC", "AveExpr", "P.Value", "adj.P.Val")]; e$tx <- dtx
  g <- G[[n]]; e <- rbind(e, data.frame(logFC = g$logFC, AveExpr = g$AveExpr, P.Value = g$P.Value, adj.P.Val = NA, tx = "Dclk1_total"))
  u <- U[[n]]; e <- merge(e, u[, .(tx, usage_log_odds = log_odds, usage_p = p, usage_ref = mean_usage_ref, usage_test = mean_usage_test)], by = "tx", all.x = TRUE)
  cbind(contrast = n, e)
}))
out$label <- ifelse(out$tx == "Dclk1_total", "Dclk1 gene total", lab[out$tx]); fwrite(out, "results/dclk1_tests.csv"); print(out, digits = 3)
# figures
long[, group := factor(group, c("RAGE24_young", "RAGE24_old", "ADER24"))]
p1 <- ggplot(long, aes(group, cpm + 0.1, colour = sex)) + geom_boxplot(outlier.shape = NA, colour = "grey50") + geom_jitter(width = 0.15, size = 1.6) +
  facet_wrap(~ label, scales = "free_y", ncol = 2) + scale_y_log10() + labs(y = "CPM (TMM, + 0.1)", x = NULL) + theme_bw(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("figures/dclk1_isoform_cpm.pdf", p1, width = 8, height = 6); ggsave("figures/dclk1_isoform_cpm.png", p1, width = 8, height = 6, dpi = 110)
p2 <- ggplot(long[tx != "Dclk1_total"], aes(short, count, fill = label)) + geom_col(position = "fill") + facet_grid(~ group, scales = "free_x", space = "free_x") +
  labs(y = "fraction of Dclk1 reads", x = NULL, fill = NULL) + theme_bw(8) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5), legend.position = "bottom") + guides(fill = guide_legend(ncol = 1))
ggsave("figures/dclk1_isoform_usage.pdf", p2, width = 10, height = 5); ggsave("figures/dclk1_isoform_usage.png", p2, width = 10, height = 5, dpi = 110)
p3 <- ggplot(long[study == "RAGE24"], aes(age_wks, cpm + 0.1)) + geom_jitter(width = 1.5) + geom_smooth(method = "lm", formula = y ~ log2(x), se = FALSE) + scale_y_log10() +
  facet_wrap(~ label, scales = "free_y") + labs(x = "age (weeks), RAGE24", y = "CPM") + theme_bw(9)
ggsave("figures/dclk1_rage24_age.pdf", p3, width = 8, height = 6)
p4 <- ggplot(long[tx == "transcript91448.NC_086020.1.nic"], aes(100 * frac_IR, usage, colour = group, shape = sex)) + geom_point(size = 2) + geom_text(aes(label = short), size = 2, vjust = -0.8, show.legend = FALSE) +
  labs(x = "library intron-retention reads (%)", y = "novel tx91448 share of Dclk1 reads") + theme_bw(9)
ggsave("figures/dclk1_novel_usage_vs_IR.pdf", p4, width = 6.5, height = 4.5)
