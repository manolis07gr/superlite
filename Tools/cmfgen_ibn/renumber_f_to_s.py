# renumber the super-level labels of CMFGEN F_TO_S files to 1..N (order of first appearance) where they are not contiguous
import os,re,sys
for f in sorted(x for x in os.listdir('.') if x.endswith('_F_TO_S')):
    src=os.path.realpath(f); L=open(src,errors='replace').read().split('\n')
    k=None; start=None
    for i,l in enumerate(L):
        if '!Entry number of link' in l: k=int(l.split()[0]); start=i+1; break
    if k is None: continue
    m={}; out=L[:start]; nmax=0
    for l in L[start:]:
        t=l.split()
        if len(t)>=k and re.fullmatch(r'\d+',t[k-1]):
            lab=int(t[k-1]); nmax=max(nmax,lab)
            if lab not in m: m[lab]=len(m)+1
            # replace the k-th token keeping the layout
            parts=re.split(r'(\s+)',l); idx=[j for j,p in enumerate(parts) if p and not p.isspace()]
            j=idx[k-1]; w=len(parts[j]); parts[j]=str(m[lab]).rjust(w); l=''.join(parts)
        out.append(l)
    if nmax!=len(m):
        os.remove(f); open(f,'w').write('\n'.join(out)); print(f,'renumbered',len(m),'labels (max was',nmax,')')
