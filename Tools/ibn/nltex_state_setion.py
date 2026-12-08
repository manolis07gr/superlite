"""setion.py <state in> <state out> <cells a-b> <Z,Z,..> <stage> [T]: move the populations of the
ions above <stage> of these elements into <stage> (shares of its current states), optionally set T_e."""
import sys, numpy as np
sys.argv_save=sys.argv[:]
sys.argv=['x','table']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'nltex_ions_conv.py')).read().split("ROM=")[0])
fi,fo,cr,zs,stg=sys.argv_save[1:6]; T=float(sys.argv_save[6]) if len(sys.argv_save)>6 else None
a,b=map(int,cr.split('-')); zs=[int(z) for z in zs.split(',')]; stg=int(stg)
L=open(fi).read().splitlines(); head=L[:4]
Z,NS,H,X=rd(fi); G=groups(Z,NS)
for c in range(a-1,b):
    for z in zs:
        gz=[(st,sl) for zz,st,sl in G if zz==z]
        tgt=[sl for st,sl in gz if st==stg][0]
        keep=float(__import__('os').environ.get('SEED','0'))
        mv=(1-keep)*sum(X[c,sl].sum() for st,sl in gz if st>stg)
        for st,sl in gz:
            if st>stg: X[c,sl]*=keep
        p=X[c,tgt]; 
        if p.sum()<=0: p=np.zeros_like(p); p[0]=1
        X[c,tgt]+=mv*p/p.sum()
    if T: H[c,3]=min(H[c,3],T)
with open(fo,'w') as f:
    f.write('\n'.join(head)+'\n')
    for c in range(len(H)):
        f.write(' '.join('%.8e'%v for v in H[c])+'\n')
        f.write(' '.join('%.6e'%v for v in X[c])+'\n')
