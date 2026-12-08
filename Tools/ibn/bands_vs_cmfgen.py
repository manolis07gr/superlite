import sys, numpy as np
sys.path.insert(0,'/home/user/superlite/Tools/obs'); from common import cmfgen_fl, sl
cl,cf = cmfgen_fl('/home/user/dl/zenodo_8069692/all/pwr2e42_he4p0_CDS_3e15.fl')
B=[(1000,1500),(1500,2000),(2000,2700),(2700,2900),(2900,4000),(3800,4500),(4000,5500),(5500,8000),(8000,9500),(1000,25000)]
def bint(l,f,a,b):
    m=(l>=a)&(l<=b); return np.trapezoid(f[m],l[m])
print('%-40s'%'model'+''.join('%11s'%('%d-%d'%b) for b in B))
for p in sys.argv[1:]:
    l,f = sl(p)
    print('%-40s'%p[-40:]+''.join('%11.3f'%(bint(l,f,a,b)/bint(cl,cf,a,b)) for a,b in B))
