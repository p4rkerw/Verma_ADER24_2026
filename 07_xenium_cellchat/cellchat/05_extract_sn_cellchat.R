# Extract interaction tables from the single-nucleus CellChat (gex_aggr_prep/step5_cellchat.rds; RAID25 multiome, Vehicle vs DIN1,
# expression-only, CellChatDB.mouse full DB, min.cells 10; made by RAID25-main/gex_prep/step5_cellchat.R).
# Outputs: results/sn_compare/sn_net_<Vehicle|DIN1>.csv.gz (significant L-R, all annotations), sn_netP_<...>.csv.gz, sn_groups.csv
suppressMessages({ library(CellChat); library(data.table) })
cc <- readRDS("/work/gex_aggr_prep/step5_cellchat.rds")
O <- "/work/ader24_xenium/results/sn_compare"
for (nm in names(cc@net)) {
  n <- as.data.table(subsetCommunication(cc, slot.name = "net")[[nm]]); fwrite(n, file.path(O, sprintf("sn_net_%s.csv.gz", nm)))
  p <- as.data.table(subsetCommunication(cc, slot.name = "netP")[[nm]]); fwrite(p, file.path(O, sprintf("sn_netP_%s.csv.gz", nm)))
  cat(nm, nrow(n), "L-R rows;", length(unique(n$pathway_name)), "pathways\n")
}
fwrite(data.table(dataset = rep(names(cc@idents)[names(cc@idents) != "joint"], each = 1), groups = sapply(cc@idents[names(cc@idents) != "joint"], function(x) paste(levels(droplevels(x)), collapse = ","))),
       file.path(O, "sn_groups.csv"))
