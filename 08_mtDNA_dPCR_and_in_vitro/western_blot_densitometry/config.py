"""DCLK1 blot <-> GAPDH blot pairs. dclk1 = (file, deck, slide giving lanes); gapdh = (file, deck, slide) when the slide
places it, else (file, None, None) and lanes are detected from its bands. pairing: how the GAPDH was chosen."""
D = "Sept_23_2026"
BLOTS = [
 dict(id="ADER24_A", title="ADER-24 set A kidney (ade diet)", dclk1=("ADER-24_NEW/ADER_DCLK1_A.tif", D, 3), gapdh=("ADER-24_NEW/gapdh_DCLK1.tif", None, None),
      pairing="filename (gapdh_DCLK1, no _B suffix = set A); no slide shows this GAPDH"),
 dict(id="ADER24_B", title="ADER-24 set B kidney (ade diet)", dclk1=("ADER-24_NEW/ADER_DCLK1_B_1.tif", D, 4), gapdh=("ADER-24_NEW/gapdh_DCLK1_B.tif", None, None),
      pairing="filename (gapdh_DCLK1_B); no slide shows this GAPDH"),
 dict(id="RAID25_DCLK1", title="RAID-25 kidney, vehicle vs DCLK1-IN-1", dclk1=("RAID-25_NEW/RAID_DCLK1_1.tif", D, 12), gapdh=("RAID-25_NEW/GAPDH/gapdh_DCLK1_1.tif", None, None),
      pairing="filename (RAID-25_NEW/GAPDH/gapdh_DCLK1_1)"),
 dict(id="RAID25_pDCLK1", title="RAID-25 kidney pDCLK1, vehicle vs DCLK1-IN-1", dclk1=("RAID-25_NEW/RAID_pDCLK1_1.png", D, 14), gapdh=("RAID-25_NEW/GAPDH/gapdh_pDCLK1_2.tif", None, None),
      pairing="filename (RAID-25_NEW/GAPDH/gapdh_pDCLK1_2)"),
 dict(id="HEK_RPTEC_PTEC_ade", title="HEK293T, RPTEC, PTEC ± ade 4 mM", dclk1=("AD_WB_06.05.26/2nd/B.png", D, 26), gapdh=("AD_WB_06.05.26/gapdh/B.png", D, 27),
      pairing="slide (Sept_23_2026 s26/27)"),
 dict(id="HEK_KO_ade_serum", title="HEK293T WT vs DCLK1-KO, ade 4 mM 24 h ± serum", dclk1=("AD_WB_06.05.26/2nd/C.png", D, 28), gapdh=("AD_WB_06.05.26/gapdh/C.png", D, 28),
      pairing="slide (Sept_23_2026 s28/29)"),
 dict(id="HEK_RPTEC_KO_ade", title="HEK293T and RPTEC WT vs DCLK1-KO ± ade 4 mM", dclk1=("AD_WB_06.05.26/2nd/A.png", D, 31), gapdh=("AD_WB_06.05.26/gapdh/A.png", D, 30),
      pairing="slide (Sept_23_2026 s30/31)"),
 dict(id="P4_KO_lines", title="4th-passage HEK293T, RPTEC, PTEC DCLK1-KO", dclk1=("AD_WB_06.05.26/UV_HEK/UV.png", D, 32), gapdh=("AD_WB_06.05.26/UV_HEK/GAPDH_2.png", None, None),
      pairing="same folder, 11 sample lanes (the slide shows gapdh/B.png, which has only 9 lanes and belongs to the ade blot)"),
 dict(id="HEK_ade_24h_JSH23", title="HEK293T ade 24 h ± JSH-23", dclk1=("adenine_cisplatin_24h_+-serum_yh/adenine_24_.tif", D, 34), gapdh=("adenine_cisplatin_24h_+-serum_yh/adenine_gapdh1.tif", None, None),
      pairing="same folder / filename, same two-ladder layout"),
 dict(id="HEK_cis_24h", title="HEK293T cis 24 h ± JSH-23", dclk1=("adenine_cisplatin_24h_+-serum_yh/cis_24_.tif", D, 35), gapdh=("adenine_cisplatin_24h_+-serum_yh/cisplatin_gapdh_1.tif", None, None),
      pairing="same folder / filename, same two-ladder layout"),
]
LADDER = [250, 150, 100, 75, 50, 37, 25, 20, 15, 10]   # Bio-Rad Precision Plus Protein standards, kDa
is_ladder = lambda l: l.strip().lower() in ("ladder", "m", "l")
is_blank = lambda l: l.strip().lower() in ("blank", "")

# DCLK1 band rows to quantify (y in the DCLK1 image, from the lane-averaged profile; all bands inside the slide's DCLK1 region)
# and the reference lane(s) for normalisation (DCLK1/GAPDH relative to the mean of these lanes).
EXTRA = {
 "ADER24_A": dict(bands=[353, 399, 444, 484], ref=lambda l: "CTRL" in l),
 "ADER24_B": dict(bands=[300, 344, 388, 431], ref=lambda l: "CTRL" in l),
 "RAID25_DCLK1": dict(bands=[357, 391, 427, 447], ref=lambda l: l.rstrip(")").endswith("_V")),
 "RAID25_pDCLK1": dict(bands=[335, 379, 418, 458], ref=lambda l: l.rstrip(")").endswith("_V")),
 "HEK_RPTEC_PTEC_ade": dict(bands=[309, 355], ref=lambda l: l == "Hek_V", band_names=["DCLK1 long isoform", "DCLK1 short isoform"], lane_frac=0.37,
                           lanes_x=[203, 272, 345, 405, 470, 530, 600, 660, 712]),   # gel smile: lane centres read from the bands (QC checked)
 "HEK_KO_ade_serum": dict(bands=[334, 377], ref=lambda l: l == "Hek_WT"),
 "HEK_RPTEC_KO_ade": dict(bands=[267, 303, 352], ref=lambda l: l == "Hek_WT_V"),
 "P4_KO_lines": dict(bands=[212, 236, 257, 292], ref=lambda l: l == "Hek_wt"),
 "HEK_ade_24h_JSH23": dict(bands=[282, 332], ref=lambda l: l == "Ad_V"),
 "HEK_cis_24h": dict(bands=[233, 258, 283], ref=lambda l: l == "cis_V"),
}
