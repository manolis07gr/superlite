# sl2xzvin.py <SuperLite state> <out dir> : CMFGEN XzV_IN departure-coefficient files (DC_METH R) from a SuperLite state
import sys,re,numpy as np
sys.argv_s=sys.argv[:]; sys.argv=['x','table']; exec(open(__import__('os').path.join(__import__('os').path.dirname(__file__),'../ibn/nltex_ions_conv.py')).read().split("ROM=")[0])
st,out=sys.argv_s[1],sys.argv_s[2]
Z,NS,H,X=rd(st)
# SL_STR: the model's input.str (default D22SCoNi); SL_VRANGE: the cells written (km/s)
import os
d=np.loadtxt(os.environ.get('SL_STR','/home/user/superlite/Runs/iin_day20/D22SCoNi/input.str'),comments='#')
r=0.5*(d[:,0]+d[:,1]); v=0.5*(d[:,2]+d[:,3])/1e5
v1,v2=map(float,os.environ.get('SL_VRANGE','1895,2265').split(','))
cells=[c for c in range(len(d)) if v1<v[c]<v2][::-1]   # outer first
cols=['he','c','n','o','ne','na','mg','si','s','ca','ti','cr','fe','co','ni']; A=dict(he=4.0026,c=12.011,n=14.007,o=15.999,ne=20.18,na=22.99,mg=24.305,si=28.085,s=32.06,ca=40.078,ti=47.867,cr=51.996,fe=55.845,co=58.933,ni=58.693)
CM={2:'He',6:'C',7:'N',8:'O',10:'Ne',12:'Mg',14:'Sk',16:'S',20:'Ca',26:'Fe',27:'Co',28:'Nk'}
RN=['I','2','III','IV','V','SIX']
h=6.62607e-27;k=1.380649e-16;me=9.10938e-28;c_=2.99792458e10
want=open(os.environ.get('SL_ATOMLIST','superlite_atoms.txt')).read().split()
off=0
for z,ns in zip(Z,NS):
    fs=sorted([a for a in atl if re.fullmatch(SYM[z]+r'\d+\.atom',a)],key=lambda a:int(re.findall(r'\d+',a)[0]))
    info=[]; s0=off
    for a in fs:
        L=open(ATOMS+'/'+a).read().splitlines()
        stage=int(next(l for l in L if l.startswith('ion ')).split()[1]); chi=float(next(l for l in L if l.startswith('chi')).split()[1])
        gion=float(next(l for l in L if l.startswith('gion')).split()[1])
        i0=next(i for i,l in enumerate(L) if l.startswith('nlev')); nl=int(L[i0].split()[1])
        lev=[l.split() for l in L[i0+2:i0+2+nl]]
        info.append(dict(a=a,stage=stage,chi=chi,gion=gion,g=np.array([float(t[2]) for t in lev]),E=np.array([float(t[3]) for t in lev]),sl=np.array([int(t[-1]) for t in lev]),s0=s0))
        s0+=max(info[-1]['sl'])
    top=s0   # top state index
    for j,io in enumerate(info):
        if io['a'] not in want: continue
        name=CM[z]+RN[io['stage']-1]; nl=len(io['g'])
        rows=[]
        for c in cells:
            T=H[c,3]; ne=H[c,4]; rho=H[c,2]
            nel=rho*d[c,8+cols.index(SYM[z])]/(A[SYM[z]]*1.6605e-24)
            def levpop(o,cc):
                w=o['g']*np.exp(-(o['E']-o['E'].min())*h*c_/(k*T)); p=np.zeros(len(w))
                for q in set(o['sl']):
                    m=o['sl']==q; p[m]=X[cc,o['s0']+q-1]*w[m]/w[m].sum()
                return p*nel
            n=levpop(io,c)
            if j+1<len(info):
                nx=levpop(info[j+1],c); di=nx[info[j+1]['sl']==1].sum()
            else:
                di=X[c,top]*nel
            di=max(di,1e-200)
            phi=(io['g']/io['gion'])*(h*h/(2*np.pi*me*k*T))**1.5*np.exp(np.minimum((io['chi']-io['E'])*h*c_/(k*T),700))
            nstar=di*ne*phi
            b=np.clip(n/np.maximum(nstar,1e-300),1e-30,1e30)
            rows.append((r[c]/1e10,di,ne,T/1e4,b))
        with open('%s/%s_IN'%(out,name),'w') as f:
            # '!Format date' line: without it CMFGEN's REGRID_LOG_DC_V1 adds 1 to every departure
            # coefficient when the last value read is below 0.2 (it takes the file for b-1); with it the
            # depth records carry 7 values (R, ion density, n_e, T, two unused, clumping factor)
            f.write('                 24-FEB-2004              !Format date\n')
            f.write(' %.4e %.4e %d %d\n'%(0.0,0.0,nl,len(rows)))
            for R,di,ne,T,b in rows:
                f.write(' %.8e %.6e %.6e %.6e 0.0 0.0 1.0\n'%(R,di,ne,T))
                for q in range(0,nl,8): f.write(''.join(' %.5e'%x for x in b[q:q+8])+'\n')
        print(name,'levels',nl,'b range %.1e-%.1e'%(min(rw[4].min() for rw in rows),max(rw[4].max() for rw in rows)))
    off+=ns
