# For every CellChatDB.mouse interaction: annotation, all ligand/receptor genes (complex subunits expanded), and whether all of them are
# on the Xenium panel (4,047 genes in step2_xenium_adata_filt.h5ad). Output: results/sn_compare/lr_panel_coverage.csv
suppressMessages({ library(CellChat); library(rhdf5); library(data.table) })
genes <- as.character(h5read("/work/ader24_xenium/data/step2_xenium_adata_filt.h5ad", "var/_index"))
db <- CellChatDB.mouse; I <- as.data.table(db$interaction, keep.rownames = "id")
cx <- db$complex; sub <- function(x) { if (x %in% rownames(cx)) { v <- unlist(cx[x, ]); v[v != ""] } else x }
I[, lig_genes := sapply(ligand, function(x) paste(sub(x), collapse = ";"))]
I[, rec_genes := sapply(receptor, function(x) paste(sub(x), collapse = ";"))]
I[, all_in_panel := mapply(function(a, b) all(c(strsplit(a, ";")[[1]], strsplit(b, ";")[[1]]) %in% genes), lig_genes, rec_genes)]
fwrite(I[, .(interaction_name, interaction_name_2, pathway_name, annotation, ligand, receptor, lig_genes, rec_genes, all_in_panel)], "/work/ader24_xenium/results/sn_compare/lr_panel_coverage.csv")
print(I[, .(n = .N, in_panel = sum(all_in_panel)), by = annotation])
