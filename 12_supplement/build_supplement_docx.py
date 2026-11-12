"""Supplementary Information (2026-11-12): Table S1, Supplemental Figures 1-13 with legends, Supplemental Data 1.
Figures from compose_supp.py. Output: manuscript/ader24_supplement_2026-11-12.docx"""
import os
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
D = os.path.dirname(os.path.abspath(__file__)); OUT = "/mnt/h/scratch/RAID25/manuscript/ader24_supplement_2026-11-12.docx"
TITLE = "DCLK1 drives the pro-fibrotic phenotype of injured proximal tubule cells in adenine-induced chronic kidney disease"
doc = Document(); st = doc.styles["Normal"]; st.font.name = "Arial"; st.font.size = Pt(10)
for s in doc.sections: s.left_margin = s.right_margin = Inches(0.5); s.top_margin = s.bottom_margin = Inches(0.5)
r = doc.add_paragraph().add_run("Supplementary Information"); r.bold = True; r.font.size = Pt(14)
doc.add_paragraph().add_run(TITLE).italic = True
doc.add_paragraph("Contents: Table S1; Supplemental Figures 1–13 with legends; Supplemental Data 1.")
def legend(title, body):
    p = doc.add_paragraph(); p.add_run(title + " ").bold = True; p.add_run(body); p.paragraph_format.space_after = Pt(6)

doc.add_paragraph().add_run("Table S1. Adenine-induced CKD study design (rats per group).").bold = True
rows = [("Diet", "0.5 month", "1 month", "2 months", "4 months", "Total"),
        ("Control", "4 (2F, 2M)", "8 (4F, 4M)", "8 (4F, 4M)*", "4 (2F, 2M)*", "24"),
        ("0.25% adenine", "–", "–", "12 (6F, 6M)*", "12 (6F, 6M)*", "24"),
        ("0.5% adenine", "–", "12 (6F, 6M)", "12 (6F, 6M)", "–", "24"),
        ("0.75% adenine", "12 (6F, 6M)", "12 (6F, 6M)", "–", "–", "24")]
t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Light Grid Accent 1"
for i, row in enumerate(rows):
    for j, v in enumerate(row):
        c = t.cell(i, j); c.text = v
        for pr in c.paragraphs:
            for rn in pr.runs: rn.font.size = Pt(9); rn.bold = (i == 0)
doc.add_paragraph("Rats were housed two per cage. *Single-nucleus DEFND-seq was performed on 16 of these rats: 0.25% adenine and age-matched "
                  "controls at 2 and 4 months (n = 4 per diet and time point, 2 female and 2 male). Mitochondrial DNA copy number was measured in 79 rats "
                  "(Fig. 5B shows the 67 with time-matched controls). Serum creatinine and kidney weights are shown in Fig. 1C, D.")

F = {
 1: ("Supplemental Figure 1. Injured thick ascending limb cells (ITAL).",
     "Paired pseudobulk comparison of ITAL vs TAL within rat (DEFND-seq, adenine study; 13 rats with ≥ 20 nuclei of each; DESeq2 ~ rat + group). "
     "(A) Volcano plot; red and blue, FDR < 0.05; −log10 adjusted P capped at 50. Dclk1 log2 fold change 1.87 (adjusted P = 2.2e-5). "
     "(B) Hallmark pathways at FDR < 0.05 (fgsea on the DESeq2 Wald statistic, rat–human orthologs)."),
 2: ("Supplemental Figure 2. Dclk1 expression and isoform composition by cell type.",
     "(A) Dclk1 expression by cell type in control (FALSE) and adenine-fed (TRUE) rats (DEFND-seq, 8 vs 8 rats). Dot size, percentage of nuclei expressing Dclk1; "
     "color, average expression. (B) Left, mature Dclk1 expression (UMIs per 100,000 nuclear UMIs, log scale) vs kinase share (kinase / (kinase + α) mature UMIs; "
     "Wilson 95% CI; point area proportional to UMIs) per cell type in all 22 single-nucleus libraries; dashed line, pooled share (24%). Right, control → adenine "
     "change in the adenine study for cell types with ≥ 10 mature UMIs in both groups (IPT2 1.3 → 5.2; FIB 2.4 → 5.6), with an unchanged kinase share."),
 3: ("Supplemental Figure 3. DCLK1 immunostaining in rat kidney. [PLACEHOLDER]",
     "DCLK1 immunostaining of kidney cortex from adenine-fed and control rats showing DCLK1+ tubular epithelial cells and fibroblasts, with rabbit IgG isotype "
     "control. [Images, antibody dilution, magnification and scale bars to be supplied.]"),
 4: ("Supplemental Figure 4. RNA support for loss of the Y chromosome in rat nuclei.",
     "(A) chrY gene expression (log2 observed / expected relative to XY nuclei of the same library and cell type; 95% CI) in male nuclei called XY, loss of Y "
     "(LOY) or gain of Y by the depth-aware chrY mixture model, in DEFND-seq (ADER24) and multiome (RAID25); numbers, nuclei. "
     "(B) chrY RNA vs chrY DNA (log2 observed / expected, binned). Autosomal RNA support for losses is shown in Fig. 2E."),
 5: ("Supplemental Figure 5. Loss of Y by cell type in rat kidney.",
     "LOY call rate per cell type relative to all testable male nuclei of the same study (log2), cell types with ≥ 100 testable nuclei. Left, DEFND-seq "
     "(ADER24; LOY mixture prevalence 0.65%); right, multiome (RAID25; 1.06%). In multiome, LOY is enriched in plasma cells, monocytes and fibroblasts; "
     "the DEFND-seq ranking differs and its LOY calls have weaker RNA support (Supplemental Fig. 4)."),
 6: ("Supplemental Figure 6. Fibroblast expansion and the absolute burden of loss-carrying cells.",
     "DEFND-seq, 8 control and 8 adenine-fed rats. From left: fibroblast share of nuclei per rat (Mann–Whitney p = 0.001); per-nucleus loss rate in fibroblasts "
     "and other cells, which did not change with diet; loss-carrying fibroblasts per 1,000 nuclei; and the percentage of nuclei with any loss in control kidneys, "
     "in control kidneys re-weighted to the adenine cell-type composition (control per-cell rates), and in adenine-fed kidneys. Losses: CHASM chromosome "
     "dispersion calls on autosomes, excluding chromosomes 10 and 12. Points are rats; open and filled symbols, 2 and 4 months."),
 7: ("Supplemental Figure 7. Gain calls and the adenine diet.",
     "CHASM chromosome dispersion calls (adjusted P < 0.001), DEFND-seq unless stated. (A) Per-rat percentage of nuclei with gains (top) and losses (bottom) on "
     "autosomes (excluding chromosomes 10 and 12), on chrX, in the matched shuffled-bin null and in excess of the null; Mann–Whitney p, control vs adenine. "
     "(B) log2 ratio of adenine to control CNA rates per cell type for gains (top) and losses (bottom), 95% bootstrap CIs over libraries. "
     "(C) CNA events per 100 nuclei vs library median depth for gains (left) and losses (right); lines, log2(rate) ~ diet + log2(depth). "
     "(D) Library-level logistic models (22 libraries, DEFND-seq and multiome) for any CNA, gains and losses on autosomes and any CNA on chrX: odds ratios (95% CI) "
     "for adenine, sex, age and assay; filled, permutation p < 0.05. The cell-level GEE odds ratio for gains quoted in the text (0.21) is depth-adjusted and "
     "clustered by rat."),
 8: ("Supplemental Figure 8. Chromosome-level variability in rat DEFND-seq and multiome.",
     "(A) Ratio of copy-number SD in no-call nuclei (DEFND-seq / multiome) per chromosome vs chromosome GC content (Spearman ρ = 0.90); red, chromosomes 10 and 12, "
     "excluded from calling. (B) Excess copy-number SD per library (SD in no-call nuclei after subtracting counting noise, 4 × mean 1/expected count) for all "
     "chromosomes and excluding chromosomes 10 and 12; lines and numbers, medians."),
 9: ("Supplemental Figure 9. RNA support for sub-chromosomal losses in the human atlas.",
     "cis RNA log2 observed / expected for genes within sub-chromosomal losses ≥ 20 Mb (dark) and for whole-chromosome losses (light) per cell type in "
     "multiome nuclei (CHASM wavelet SVD call set; autosomes); numbers, sub-chromosomal events. Dashed line, one-copy loss (−1)."),
 10: ("Supplemental Figure 10. Loss of Y by cell type in the human kidney atlas.",
      "LOY as a percentage of male nuclei per cell type (depth-aware mixture model; 95% CI) in the 202-library atlas; dashed line, overall 8.3%."),
 11: ("Supplemental Figure 11. Human kidney DEFND-seq.",
      "(A, B) Fraction of chrX (all nuclei; A) and male-specific chrY (XY nuclei; B) 1 Mb bins covered per nucleus vs log10 fragments per nucleus in human "
      "DEFND-seq (2 donors, 7,887 nuclei) and atlas multiome libraries (up to 1,000 nuclei per library); contours enclose 10–90% of the density. "
      "(C) DEFND-seq loss calls with no correction, a per-nucleus nucleosome-depletion covariate (TSS fraction and FRiP), leave-one-chromosome-out technical "
      "factors, or both (final). Left, percentage of nuclei with at least one autosomal loss in real data and in the matched shuffled-bin null (threshold chosen "
      "so that ≤ 0.3% of null nuclei carry a loss). Right, cis RNA log2 observed / expected of called losses for all, low-GC and GC-rich chromosomes; dashed line, "
      "one-copy loss. (D) Corrected loss rate per cell type (cell types with ≥ 100 nuclei)."),
 12: ("Supplemental Figure 12. Transcription factor motif accessibility after DCLK1-IN-1.",
      "chromVAR motif accessibility in fibroblasts and IPT2 (single-nucleus multiome, 3 vehicle vs 3 DCLK1-IN-1 rats; 746 JASPAR2020 motifs, none at FDR < 0.1). "
      "Color, difference in mean chromVAR z-score (DCLK1-IN-1 − vehicle) adjusted for FRiP; size, P value; ringed, P < 0.05."),
 13: ("Supplemental Figure 13. Dclk1 and Dcdc2a in mouse models of kidney injury.",
      "Plots from Kidney Interactive Transcriptomics (humphreyslab.com/SingleCell, accessed 2026-11-12). "
      "(A, B) Mouse ischemia–reperfusion injury (IRI) snRNA-seq (Kirita et al. 2020, PMID 32571916): Dclk1 (A) and Dcdc2a (B) by cell type and time point; "
      "NewPT2, failed-repair proximal tubule. (C, D) Mouse IRI and unilateral ureteral obstruction (UUO) sci-RNA-seq3 (Li et al. 2022, PMID 36265491): "
      "Dclk1 (C) and Dcdc2a (D) by time point (top) and cell type (bottom); FR-PTC, failed-repair proximal tubule cells. (E, F) Mouse UUO day 14 snRNA-seq "
      "(Wu et al. 2019, PMID 30510133): Dclk1 (E) and Dcdc2a (F). (G, H) Mouse diabetic kidney disease (db/db) and treatments (Wu et al. 2022, PMID 35709763): "
      "Dclk1 (G) and Dcdc2a (H). Across models, Dclk1 is largely restricted to fibroblasts (and JGA in UUO) and nearly absent from injured proximal tubule, "
      "whereas Dcdc2a is expressed in failed-repair proximal tubule (IRI NewPT2, FR-PTC), healthy proximal tubule in UUO and parietal epithelial cells; in DKD, "
      "Dcdc2a is mainly in parietal epithelial cells and podocytes."),
}
import json
MAN = json.load(open(f"{D}/figs_v2/manifest.json"))
from PIL import Image
for n, (title, body) in F.items():
    pages = MAN.get(str(n), [f"{D}/figs/FigS{n}.png"])        # Fig 3 placeholder comes from compose_supp.py
    for f in pages:
        doc.add_page_break()
        w, h = Image.open(f).size; wi, hi = w / 300, h / 300
        k = min(1.0, 7.5 / wi, 9.6 / hi)                      # place at true size (text stays ~7-8 pt)
        p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.add_run().add_picture(f, width=Inches(wi * k))
    legend(title, body)
doc.add_page_break()
legend("Supplemental Data 1. Kidney somatic CNA explorer.",
       "Interactive HTML explorer of the rat (DEFND-seq and multiome) and human (202-library atlas and DEFND-seq) somatic CNA calls, loss of Y, cis RNA "
       "validation and trans-gene expression by cell type (kidney_somatic_cna_explorer.html). [Hosting location / file name to be confirmed.]")
doc.save(OUT); print(OUT)
