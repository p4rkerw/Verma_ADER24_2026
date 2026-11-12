"""Extract single-nucleus GEX reads over the Dclk1 locus (GRCr8 NC_086020.1, + strand) from every cellranger BAM in the
Seurat object (step2_anno_40: 16 ADER24 DEFND-RNA + 6 RAID25 Multiome libraries).
Keeps reads with a cell barcode (CB) present in step2_anno_40 (core barcode + library; the aggr -N suffix is dropped) and a UMI (UB), MAPQ 255, primary alignment.
Output: snrna/data/dclk1_reads.tsv.gz (one row per read: library, cell, UMI, strand, start, end, n splice junctions, junction list)."""
import pysam, csv, gzip, os, sys
ROOT = "/mnt/h/scratch/RAID25"; CHR, S, E = "NC_086020.1", 141555000, 141870000
cells = {}
for r in csv.DictReader(open(f"{ROOT}/gex_aggr_prep/step2_anno_40.csv")):
    cells.setdefault(r["library_id"], set()).add(r["barcode"].split("-")[0] + "-1")  # aggr suffix -> per-library "-1"
def bam(lib):
    if lib.startswith("RAID25"): return f"/mnt/z/RAID25/cellranger_arc/{lib}/outs/gex_possorted_bam.bam"
    return f"/mnt/z/ADER24/cellranger/{lib}/outs/possorted_genome_bam.bam"
out = gzip.open(f"{ROOT}/ader24_longread/snrna/data/dclk1_reads.tsv.gz", "wt")
out.write("library\tbarcode\tumi\tstrand\tstart\tend\tn_junc\tjunctions\n")
for lib in sorted(cells):
    b = pysam.AlignmentFile(bam(lib)); n = 0
    for a in b.fetch(CHR, S, E):
        if a.is_secondary or a.is_supplementary or a.mapping_quality < 255 or not a.has_tag("CB") or not a.has_tag("UB"): continue
        cb = a.get_tag("CB")
        if cb not in cells[lib]: continue
        j = []; pos = a.reference_start
        for op, ln in a.cigartuples:
            if op == 3: j.append(f"{pos}-{pos + ln}")
            if op in (0, 2, 3, 7, 8): pos += ln
        out.write(f"{lib}\t{cb}\t{a.get_tag('UB')}\t{'-' if a.is_reverse else '+'}\t{a.reference_start + 1}\t{a.reference_end}\t{len(j)}\t{','.join(j)}\n"); n += 1
    print(lib, n, flush=True)
out.close()
