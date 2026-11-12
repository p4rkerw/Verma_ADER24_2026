"""Assign each western blot image file to slide(s) whose lane labels apply, with the image region shown on the slide."""
import os, json, numpy as np, cv2
from PIL import Image
W="/mnt/h/scratch/RAID25/western_blot"; S=os.path.dirname(os.path.abspath(__file__))
m=json.load(open(f"{S}/match2.json")); R={(r["deck"],r["slide"]):r for r in json.load(open(f"{S}/media/slides.json"))}
tm=json.load(open(f"{S}/tmatch.json"))
def gray(p): im=Image.open(p); im.seek(0); return np.asarray(im.convert("L"),np.float32)
A={}   # src -> list of dict(deck,slide,pic,region=(x0,y0,x1,y1) in src px, how)
def add(src,dk,sl,pi,reg,how):
    A.setdefault(src,[]).append(dict(deck=dk,slide=sl,pic=pi,region=[float(v) for v in reg],how=how))
# 1. full-frame matches
for src,v in m.items():
    w,h=Image.open(f"{W}/{src}").size
    for dk,sl,pi,c in v["ppt"]:
        if c<0.97: continue
        l,t,r,b=R[(dk,sl)]["pics"][pi]["crop"]
        add(src,dk,sl,pi,(l*w,t*h,(1-r)*w,(1-b)*h),f"slide picture is this file (r={c})")
# 2. template matches of pre-cropped slide pictures
for dk,sl,pi,fn,src,c,(f,(x,y)) in tm:
    if c<0.93: continue
    pc=R[(dk,sl)]["pics"][pi]; g=Image.open(pc["file"]).size; l,t,r,b=pc["crop"]
    tw=g[0]*(1-max(l,0)-max(r,0)); th=g[1]*(1-max(t,0)-max(b,0))
    # the template is the visible (cropped) region; slide crop already applied -> region covers the visible area
    add(src,dk,sl,pi,(2*x,2*y,2*x+2*f*tw,2*y+2*f*th),f"slide picture is a cropped screenshot of this file (template r={c})")
# the same image hash appears on several slides -> propagate
byhash={}
for k,r in R.items():
    for i,pc in enumerate(r["pics"]): byhash.setdefault(pc["hash"],[]).append((k[0],k[1],i))
for src,L in list(A.items()):
    for a in list(L):
        h=R[(a["deck"],a["slide"])]["pics"][a["pic"]]["hash"]
        for dk,sl,pi in byhash[h]:
            if not any(b["deck"]==dk and b["slide"]==sl and b["pic"]==pi for b in L):
                if R[(dk,sl)]["pics"][pi]["crop"]==R[(a["deck"],a["slide"])]["pics"][a["pic"]]["crop"]:
                    add(src,dk,sl,pi,a["region"],a["how"])
# 3. other exposures / re-imaging of the same membrane: shift region by phase correlation
SIB=[]
for src,v in m.items():
    if src in A: continue
    for s,c in v["sib"]:
        if s in A and c>=0.93 and os.path.dirname(s)==os.path.dirname(src): SIB.append((src,s,c)); break
SIB+= [("ADER-24_NEW/NFKB_4.tif","ADER-24_NEW/NFKB_1.tif",None),("ADER-24_NEW/ADER_B_IKKB.tif","ADER-24_NEW/ADER_B_IKKB_1.tif",None),
       ("RAID-25_NEW/NFKB_3.tif","RAID-25_NEW/NFKB_4.png",None),("RAID-25_NEW/NFKB_2.tif","RAID-25_NEW/NFKB_4.png",None),
       ("RAID-25_NEW/NFKB_4.tif","RAID-25_NEW/NFKB_4.png",None),("RAID-25_NEW/RD_MTCO2_3.tif","RAID-25_NEW/RD_MTCO2_2.tif",None),
       ("adenine_08.03.26/best/adenine_gapdh_hr.tif","AD_WB_06.05.26/gapdh/B.png",None),("adenine_08.03.26/B.png","AD_WB_06.05.26/2nd/B.png",None)]
for src,ref,c in SIB:
    if src in A: continue
    a=gray(f"{W}/{src}"); b=gray(f"{W}/{ref}")
    if a.shape!=b.shape: continue
    win=cv2.createHanningWindow(a.shape[::-1],cv2.CV_32F)
    (dx,dy),resp=cv2.phaseCorrelate(b-b.mean(),a-a.mean(),win)
    for x in A[ref]:
        x0,y0,x1,y1=x["region"]
        add(src,x["deck"],x["slide"],x["pic"],(x0+dx,y0+dy,x1+dx,y1+dy),f"same membrane as {os.path.basename(ref)} (other exposure; shift {dx:.0f},{dy:.0f} px)")
json.dump(A,open(f"{S}/assign.json","w"),indent=1)
print(len(A),"files assigned")
for k in sorted(A): print(k, sorted({(a['deck'][:4]+a['deck'][-4:],a['slide']) for a in A[k]}))
