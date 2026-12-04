# stratified SN_HYDRO_DATA for CMFGEN from Tools/ibn_cds_reference.py output (gen_scr, vmin 1900):
# Fe group split 55% Fe / 45% Co (as the SuperLite twins), N and Na dropped (renormalized),
# isotopes Fe56 = Fe, Co56 = Co (all of the twin's Co is 56Co: 2.68e41 erg/s of decay),
# starting T from the SuperLite D22SCr state (in velocity), clipped to 4-20 kK;
# usage: [vmax km/s (2250: the outer wing above 3.6 sigma holds < 2e-4 of the mass)] [output]
import numpy as np, re
src='/home/user/sl_runs/d22/gen_scr2/SN_HYDRO_DATA'; import sys
VMAX=float(sys.argv[1]) if len(sys.argv)>1 else 2250.
out=sys.argv[2] if len(sys.argv)>2 else '/home/user/sl_runs/d22/cmf_s2/SN_HYDRO_DATA'
txt=open(src).read().split('\n')
blocks={}; order=[]; head=[]; cur=None
for l in txt:
    if l.strip() and re.match(r'^\s*[A-Za-z]',l) and not l.startswith('!') and 'Number of' not in l and 'Time(days)' not in l:
        cur=l.strip(); blocks[cur]=[]; order.append(cur); continue
    if cur is None: head.append(l); continue
    blocks[cur]+= [float(x) for x in l.split()]
B={k:np.array(v) for k,v in blocks.items()}
keep=B['Velocity (km/s)']<=VMAX*1.0001
B={k:(x[keep] if len(x)==len(keep) else x) for k,x in B.items()}
v=B['Velocity (km/s)']; n=len(v)
# temperatures from the D22SCr state (cell centres in velocity, from input.str)
a=np.loadtxt('/home/user/superlite/Runs/iin_day20/D22SCr/input.str',comments='#'); vc=0.5*(a[:,2]+a[:,3])/1e5
T=[]
for l in open('/home/user/sl_runs/d22/runscr/D22SCr/output.nltex_state'):
    t=l.split()
    if len(t)==5 and not l.startswith('#') and 'E+0' in t[3]: T.append(float(t[3]))
T=np.array(T); Tv=np.interp(v,vc,T); B['Temperature (10^4 K)']=np.clip(Tv,4000.,20000.)/1e4
fe=B['IRON mass fraction']; B['IRON mass fraction']=0.55*fe; B['COB mass fraction']=0.45*fe
drop=['NIT mass fraction','SOD mass fraction']
els=[k for k in order if k.endswith('mass fraction') and not k.startswith('IRON  56') and k not in drop]+['COB mass fraction']
tot=sum(B[k] for k in els)
for k in els: B[k]=B[k]/tot
B['IRON  56  mass fraction']=B['IRON mass fraction']; B['COB  56  mass fraction']=B['COB mass fraction']
iso=['IRON  56  mass fraction','COB  56  mass fraction']
with open(out,'w') as f:
    f.write('! Stratified he4p0 Ibn shell (Dessart+22 pwr2e42_he4p0_CDS_3e15 twin, D22SCr), homologous; T from SuperLite D22SCr\n')
    f.write('  Number of data points: %d\n  Number of mass fractions: %d\n  Number of isotopes: 2\n'%(n,len(els)))
    f.write('  Time(days) since explosion: 173.601111\n\n')  # 0.01 d before SN_AGE: nonzero decay step (INS_DEP)
    def vec(title,x):
        f.write(' %s\n'%title)
        for i in range(0,len(x),8): f.write(''.join('%16.8E'%y for y in x[i:i+8])+'\n')
        f.write('\n')
    for k in ['Radius grid (10^10 cm)','Velocity (km/s)','Sigma (dlnV/dlnR-1)','Temperature (10^4 K)','Density (gm/cm^3)','Kappa (cm^2/g)','Electron density (/cm^3)','Atom density (/cm^3)']: vec(k,B[k])
    for k in els: vec(k,B[k])
    for k in iso: vec(k,B[k])
print(n,'points; elements',[k.split()[0] for k in els]); print('T range',B['Temperature (10^4 K)'].min(),B['Temperature (10^4 K)'].max())
