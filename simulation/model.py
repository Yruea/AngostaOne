"""Angosta One bore/damper follow-up. Same provisional driver model as the prior conversation.
Not calibrated with actual complex source data. Relative matched comparisons only.
"""
from pathlib import Path
import numpy as np
import sys,json,itertools
BASE=Path(__file__).resolve().parent
CAD=BASE.parent/'inputs/cad'
sys.path.insert(0,str(CAD))
import simulate_acoustics as a
F=np.unique(np.r_[np.geomspace(20,40000,700),20,100,1000,1500,2000,3000,5000,8000,10000,12000,15000,18000,20000,30000,40000])
W=2*np.pi*F;N=('DD','BA','PZT');G=a.GEOMETRY
I1=np.where(F==1000)[0][0];I15=np.where(F==15000)[0][0];I20=np.where(F==20000)[0][0]
T=np.genfromtxt(CAD/'Harman-IE-2019-AutoEq.csv',delimiter=',',names=True)
MASK=(F>=100)&(F<=10000);TRE=(F>=15000)&(F<=20000);ULTRA=(F>=20000)&(F<=40000);BASS=(F>=50)&(F<=250);MID=(F>=1500)&(F<=5000)
TARGET=np.interp(np.log(F[MASK]),np.log(T['frequency']),T['raw'])-np.interp(np.log(1000),np.log(T['frequency']),T['raw'])
db=a.db
def at(x,f):return float(np.interp(np.log(f),np.log(F),x))
def norm(h):return db(h)-db(h[...,I1:I1+1])
def electric(x,z,source=.5):
    R,rb,cb,cm,rm=x
    zd,zb,zm=z[...,0,:],z[...,1,:],z[...,2,:]
    dd=R+zd;ba=rb+1/(1j*W*cb*1e-6)+zb
    sh=1/(1/zm+1/rm);mem=1/(1j*W*cm*1e-9)+sh
    zi=1/(1/dd+1/ba+1/mem);v=zi/(source+zi)
    return np.stack([v*zd/dd,v*zb/ba,v*sh/mem],axis=-2),zi
def z_e(rdd=32,rba=25,cp=9e-9,ldd=0,lba=0):
    return np.array([rdd+1j*W*ldd,rba+1j*W*lba,1/(1j*W*cp)])
def power(d,z):return abs(d[...,0,:])**2*(1/z[...,0,:]).real*1000
def fixture(vol=1.26e-6,res=5e8):
    return 1/(1/res+1j*W*vol/(a.RHO*a.C0**2))
def refs(ddgain=0,bagain=0,mgain=0,ddfc=3000,bafc=9000,mf0=5200,mq=2.5,mtail=0):
    hp=lambda fc:(1j*F/fc)/(1+1j*F/fc)
    lp=lambda fc:1/(1+1j*F/fc)
    dd=hp(122)*lp(ddfc)**2;ba=hp(700)*lp(bafc);xx=1j*F/mf0;mem=(1+1j*F/1800)/(1+xx/mq+xx*xx)
    mdb=np.interp(np.log(F),np.log([20,1000,5000,8000,15000,20000,40000]),[91,94,110,105,107+mtail,104+mtail,101+mtail])-20*np.log10(2.5)+mgain
    return np.array([20e-6*10**((114.3+10*np.log10(1/(32*.001))+ddgain)/20)*dd/abs(dd[I1]),20e-6*10**((120+bagain)/20)*ba/abs(ba[I1]),20e-6*10**(mdb/20)*mem/abs(mem)])
adapter=a.circular_tube(F,1.5,1.5)
def src(sc,ref,pol):
    zs=np.array([np.full(len(F),s*a.RHO*a.C0/a.area(G['boundary_faces'][n]['radius_mm']),complex) for n,s in zip(N,sc)])
    zl=fixture();p=ref*(1+zs/zl)
    A,B,C,D=(adapter[:,0,0],adapter[:,0,1],adapter[:,1,0],adapter[:,1,1])
    p[2]=ref[2]*(A+B/zl+zs[2]*(C+D/zl))*pol
    return zs,p
def cases(seed=20261212):
    # Same random seed/order and parameter ranges as v0.1; matched cases across ALL candidates.
    rng=np.random.default_rng(seed);out=[(src((1,1,1),refs(),1),fixture(),z_e())];params=[]
    for i in range(256):
        g=rng.uniform([-6,-10,-6],[6,10,3]);fc=rng.uniform([1800,5000,4680,1.5,-8],[6000,15000,5720,3.5,8]);sc=10**rng.uniform(-.3,.3,3)
        vol=rng.uniform(.7,1.8)*1e-6;res=10**rng.uniform(8,9);pol=int(rng.choice([-1,1]))
        ep=[rng.uniform(27.2,36.8),rng.uniform(21.25,28.75),rng.uniform(7e-9,11e-9),rng.uniform(0,.15e-3),rng.uniform(0,.3e-3)]
        out.append((src(sc,refs(*g,*fc),pol),fixture(vol,res),z_e(*ep)));params.append([i,*g,*fc,*sc,vol,res,pol,*ep])
    return [np.array([s[0][0] for s in out]),np.array([s[0][1] for s in out]),np.array([s[1] for s in out]),np.array([s[2] for s in out])],params
(ZS,PS,LOAD,ZE),PARAMS=cases()
M={n:a.branch_matrix(F,n) for n in N}
def transfer(dia,rd,rb,idx,plen=None,damper_tol=None,shared=False,widen_branch=False):
    """Norton flow at each branch and common termination: pressure coherently combines.
    damper_tol: optional scenario-specific multipliers to stress acoustic resistance tolerance.
    Nozzle length and DD, BA branch diameters retained from source CAD; only MEMS terminal bore changes.
    """
    idx=np.asarray(idx);zz=ZS[idx];pp=PS[idx];ll=LOAD[idx]
    groups=[(N,3.8,G['junction_volume_mm3_approx'])] if shared else [(('DD',),1.8,0),(('BA',),.9,0),(('PZT',),dia,0)]
    mats=dict(M)
    if plen is not None or widen_branch:
        radius=dia/2 if widen_branch else .6
        pl=G['source_plenums']['PZT']['length_mm']
        transition=np.broadcast_to(np.eye(2,dtype=complex),(len(F),2,2)).copy()
        for k in range(10):
            transition=transition@a.circular_tube(F,pl/10,.6+(radius-.6)*(k+.5)/10)
        mats['PZT']=transition@a.circular_tube(F,plen if plen is not None else G['branches']['PZT']['length_mm'],radius)
    result=np.zeros_like(pp);den=1/ll
    for names,d,v in groups:
        nz=a.circular_tube(F,G['nozzle']['length_mm'],d/2)
        Y=np.broadcast_to(1j*W*v*1e-9/(a.RHO*a.C0**2),ll.shape).copy();ss={}
        for n in names:
            j=N.index(n);m=mats[n];A,B,C,D=m[:,0,0],m[:,0,1],m[:,1,0],m[:,1,1]
            R=[rd,rb,0][j]
            if damper_tol is not None and j<2:R=R*damper_tol[idx,j,None]
            B=B+A*R;D=D+C*R
            q=B+zz[:,j,:]*D;ss[j]=1/q;Y+=(A+zz[:,j,:]*C)/q
        A,B,C,D=nz[:,0,0],nz[:,0,1],nz[:,1,0],nz[:,1,1];denom=D+Y*B
        den=den+(C+Y*A)/denom
        for j,s in ss.items():result[:,j,:]=s/denom
    return result/den[:,None,:]*pp
def evaluate(H,x,idx,source_V=1):
    d,zi=electric(x,ZE[idx]);p=H*d*source_V;h=p.sum(axis=-2)
    r=norm(h);inc=db(h)-db(p[...,0,:]+p[...,1,:]);ratio=db(p[...,2,:])-db(p[...,0,:]+p[...,1,:])
    # Electrical real power from ideal source including source resistance; relative pressure per root W proxy only.
    pin=source_V**2*np.real(1/(zi+.5));out_per_w=db(h)-10*np.log10(np.maximum(pin,1e-30))
    m=dict(rms=np.sqrt(np.mean((r[...,MASK]-TARGET)**2,axis=-1)),maxerr=np.max(abs(r[...,MASK]-TARGET),axis=-1),
        treble_mean=r[...,TRE].mean(axis=-1),treble_min=r[...,TRE].min(axis=-1),
        treble_deficit=np.sqrt(np.mean(np.maximum(-10-r[...,TRE],0)**2,axis=-1)),
        treble_ripple=np.ptp(r[...,TRE],axis=-1),treble_peak=np.sqrt(np.mean(np.maximum(r[...,TRE]-5,0)**2,axis=-1)),
        increment=inc[...,TRE].mean(axis=-1),ratio=ratio[...,TRE].mean(axis=-1),
        abs1=db(h[...,I1]),abs_bass=db(h[...,BASS]).mean(axis=-1),abs_treble=db(h[...,TRE]).mean(axis=-1),
        mems_abs=db(p[...,2,TRE]).mean(axis=-1),dd_bass=db(p[...,0,BASS]).mean(axis=-1),ba_mid=db(p[...,1,MID]).mean(axis=-1),
        treble_eff=out_per_w[...,TRE].mean(axis=-1),bass_eff=out_per_w[...,BASS].mean(axis=-1),
        ultra_mean=r[...,ULTRA].mean(axis=-1),ultra_mems=db(p[...,2,ULTRA]).mean(axis=-1),
        power=power(d,ZE[idx]).max(axis=-1)*source_V**2,min_z=np.min(abs(zi),axis=-1),
        volts_1k=abs(d[...,2,I1])*source_V,volts_15k=abs(d[...,2,I15])*source_V,volts_20k=abs(d[...,2,I20])*source_V)
    return m,h,p
# Validate original algebra reproduces the archived solver for the shared nominal case.
def validate():
    d,_=electric([0,22,2.2,22,1000],ZE[0]);h=a.solve(F,{n:PS[0,j]*d[j] for j,n in enumerate(N)},{n:ZS[0,j] for j,n in enumerate(N)},LOAD[0],np.ones_like(F),M)
    _,ht,_=evaluate(transfer(3.8,0,0,[0],shared=True),[0,22,2.2,22,1000],[0])
    assert np.max(abs(h-ht[0]))/np.max(abs(h))<1e-9
