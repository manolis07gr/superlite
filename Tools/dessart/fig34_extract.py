#!/usr/bin/env python3
"""Structure of model A of Dessart et al. (2016, MNRAS 458, 2094; arXiv:1602.02977) at
2.0, 20.0 and 40.0 d from the vector curves of their Figs 3 and 4 (T, V, rho and the
radiative luminosity of the 8 energy groups against radius), as modelA_<epoch>_raw.npz
for build_modelA.py.  The pages as SVG: pdftocairo -svg -f 6 -l 6 paper.pdf p6.svg (Fig. 3)
and -f 7 -l 7 ... p7.svg (Fig. 4).  Each column of a figure is a separate drawing; its
tick labels are glyphs, read by hand into CAL (value, label position), with the label
position taken to the tick by dx, dy (the glyph half-width and half-height): on the
right column of Fig. 3 (20 d) this reproduces modelA_20d_raw.npz of Runs/iin_day20/D16A20
to 0.02 kK in T, 1e-3 in V [1e8 cm/s], 0.004 dex in rho and 0.0014 dex in L.
usage: fig34_extract.py <dir with p6.svg, p7.svg> <epoch: 2d|20d|40d> <out.npz>"""
import os, re, sys, collections, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pdf_vector_paths import load
def glyphs(svg):
    # sequential walk: count <path elements (same order as load()) and record <use glyph> with the path count so far
    s=open(svg).read(); out=[]; npath=0
    for m in re.finditer(r'<path [^>]*/>|<use xlink:href="#(glyph-[0-9]+-[0-9]+)" x="([-0-9.]+)" y="([-0-9.]+)"/>', s):
        if m.group(0).startswith('<path'):
            if re.search(r'd="',m.group(0)): npath+=1
        else: out.append((npath,m.group(1),float(m.group(2)),float(m.group(3))))
    return out
PY=[(29.86,114.15),(126.79,211.08),(223.72,308.01),(320.65,404.94),(417.58,501.87)]
def column(svg,col):
    L=load(svg); G=glyphs(svg)
    fr=[k for k,o in enumerate(L) if len(o['P']) in (4,5) and abs(max(a for a,b in o['P'])-min(a for a,b in o['P'])-236)<1]
    i0=fr[[1,3][col]]; i1=fr[[1,3][col]+1] if [1,3][col]+1<len(fr) else len(L)
    return L[i0:i1],[g for g in G if i0<=g[0]<i1]
# label positions decoded by hand from the glyph uses (x: left edge of a 1-glyph label; y: baseline)
CAL={
 '20d':dict(svg='p6.svg',col=1,x=[(0,44.8),(1,74.3),(2,103.8),(3,133.3),(4,162.8),(5,192.3),(6,221.8)],
   T=[(10,112.0),(20,93.0),(30,74.1),(40,55.1),(50,36.1)], V=[(0,213.6),(1,199.5),(2,185.5),(3,171.4),(4,157.4),(5,143.4),(6,129.3)],
   R=[(-11,226.2),(-12,235.6),(-13,245.0),(-14,254.3),(-15,263.7),(-16,273.1),(-17,282.4),(-18,291.8),(-19,301.2),(-20,310.5)],
   L=[(42,436.0),(41,452.9),(40,469.7),(39,486.6),(38,503.4)], cT=2, cV=56, cR=112, cL=list(range(241,249))),
 '2d':dict(svg='p6.svg',col=0,x=[(1,88.5),(2,132.9),(3,177.3),(4,221.7)],
   T=[(10,112.9),(20,98.3),(30,83.7),(40,69.2),(50,54.6),(60,40.1)], V=[(0,213.6),(2,194.9),(3,185.5),(4,176.1),(5,166.8),(6,157.4),(7,148.0),(8,138.7),(9,129.3)],
   R=[(-10,226.2),(-12,243.1),(-14,259.9),(-16,276.8),(-18,293.7),(-20,310.5)],
   L=[(43,426.2),(42,443.1),(40,476.8),(39,493.7)], cT=2, cV=45, cR=95, cL=list(range(192,200))),
 '40d':dict(svg='p7.svg',col=0,x=[(0,44.8),(1,74.3),(2,103.8),(3,133.3),(4,162.8),(5,192.3),(6,221.8)],
   T=[(10,111.8),(20,94.0),(30,76.2),(40,58.4),(50,40.6)], V=[(0,213.6),(2,179.9),(3,163.0),(4,146.2),(5,129.3)],
   R=[(-12,235.6),(-13,245.0),(-14,254.3),(-15,263.7),(-16,273.1),(-17,282.4),(-18,291.8),(-19,301.2),(-20,310.5)],
   L=[(42,431.3),(41,448.2),(40,465.0),(39,481.9),(38,498.7)], cT=2, cV=55, cR=109, cL=list(range(230,238))),
}
def fit(pairs,off):
    v=np.array([a for a,b in pairs],float); p=np.array([b for a,b in pairs])+off
    a,b=np.polyfit(p,v,1); return lambda q: a*np.asarray(q)+b
def extract(ep,base,dx=2.7,dy=-2.5):
    c=CAL[ep]; P,G=column(os.path.join(base,c['svg']),c['col'])
    fx=fit(c['x'],dx); out={}
    for key,ip,lab,ix in [('T',0,'T',c['cT']),('V',1,'V',c['cV']),('R',2,'R',c['cR'])]:
        y0,y1=PY[ip]; pts=np.array(P[ix]['P']); m=(pts[:,1]>=y0-0.01)&(pts[:,1]<=y1+0.01)
        fy=fit(c[lab],dy); out[key]=(fx(pts[m,0]),fy(pts[m,1]))
    y0,y1=PY[4]; fy=fit(c['L'],dy)
    for g,ix in enumerate(c['cL']):
        pts=np.array(P[ix]['P']); m=(pts[:,1]>=y0-0.01)&(pts[:,1]<=y1+0.01)
        out['L%d'%g]=(fx(pts[m,0]),fy(pts[m,1]))
    return out
def save(ep,base,fn,**kw):
    o=extract(ep,base,**kw); d={'rT':o['T'][0],'T':o['T'][1],'rV':o['V'][0],'V':o['V'][1],'rR':o['R'][0],'lrho':o['R'][1]}
    for g in range(8): d['rL%d'%g]=o['L%d'%g][0]; d['lL%d'%g]=o['L%d'%g][1]
    np.savez(fn,**d)
if __name__ == '__main__':
    save(sys.argv[2], sys.argv[1], sys.argv[3])
