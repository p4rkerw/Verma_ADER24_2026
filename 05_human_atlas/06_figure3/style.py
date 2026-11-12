"""Plot style constants for kidney_atlas_202 figures (the RAID25 figures_final/scripts/style.py they used no longer exists; same roles:
DIV = diverging loss-blue / neutral / gain-red colormap, INK / INK2 = text, GRID = gridlines)."""
from matplotlib.colors import LinearSegmentedColormap
INK, INK2, GRID = "#1f1e1b", "#6b6862", "#e3e0d8"
DIV = LinearSegmentedColormap.from_list("lossgain", ["#2a6f97", "#f4f3ef", "#b5473a"])
