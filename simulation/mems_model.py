"""Extended geometry and rear-volume sensitivity. Reproduces earlier proxy and uses alternate
single-resonance source impedance anchored to the same vendor-reference pressure. No CAD changes."""
from model import *
from functools import lru_cache
from scipy.optimize import minimize
ALL=np.arange(257);TRAIN=np.r_[0,np.linspace(1,256,24,dtype=int)];NOM=[0]
rng=np.random.default_rng(20261213);DTOL=np.vstack([np.ones(2),rng.uniform(.8,1.2,(256,2))])
# Reuse old source calibration reference, not measured complex source impedance.
# Alternative single-mode equivalent input acoustic impedance derived from 5.2kHz, Q2.5, Vas8mm³.
# This assumes port volume velocity equals equivalent diaphragm volume velocity, neglects front-port mesh and multi-mode behavior.
Vas=8e-9;Ca=Vas/(a.RHO*a.C0*a.C0)
f0=np.r_[5200,[r[6] for r in PARAMS]];qs=np.r_[2.5,[r[7] for r in PARAMS]]
# PARAMS: [i, ddgain, bagain, mgain, ddfc,bafc,mf0,mq,mtail,...]
Ma=1/(Ca*(2*np.pi*f0)**2);Ra=2*np.pi*f0*Ma/qs
ZA=ZS.copy();ZA[:,2,:]=Ra[:,None]+1j*W*Ma[:,None]+1/(1j*W*Ca)
zl=fixture();A,B,C,D=adapter[:,0,0],adapter[:,0,1],adapter[:,1,0],adapter[:,1,1]
PA=PS.copy();PA[:,2,:]*=(A+B/zl+ZA[:,2,:]*(C+D/zl))/(A+B/zl+ZS[:,2,:]*(C+D/zl))
def tube(length,dia):return a.circular_tube(F,length,dia/2)
@lru_cache(maxsize=300)
def tube_cached(length,dia):return tube(length,dia)
def taper(length,d1,d2,segments=8):
    if abs(d1-d2)<1e-10:return tube_cached(length,d1)
    m=np.broadcast_to(np.eye(2,dtype=complex),(len(F),2,2)).copy()
    for i in range(segments):m=m@tube_cached(length/segments,d1+(d2-d1)*(i+.5)/segments)
    return m
L0=G['branches']['PZT']['length_mm'];NOZ=G['nozzle']['length_mm'];PL=G['source_plenums']['PZT']['length_mm']
# geometry tuple: branch start and end, nozzle tip ID, branch length.
BASEG=(1.4,1.4,1.4,L0)
def mems_matrix(g):
 d1,d2,d3,L=g
 return taper(PL,1.2,d1,10)@taper(L,d1,d2)@taper(NOZ,d2,d3)
DM=M['DD']@tube_cached(NOZ,1.8);BM=M['BA']@tube_cached(NOZ,.9)
# Apply dampers at junction before nozzle, mirroring original v0.3 model.
def transfer_custom(g,rd,rb,idx,source_kind='matched',rear_volume=None,dd_exit=1.8,ba_exit=.9):
 idx=np.asarray(idx);Z0=ZS if source_kind=='matched' else ZA;P0=PS if source_kind=='matched' else PA
 zz=Z0[idx].copy();pp=P0[idx];load=LOAD[idx]
 if rear_volume is not None:
    # Ideal compact sealed external rear chamber added to the open-rear acoustic source impedance.
    # Not a fitted cavity model. No vent or shell-wall modes, no double-counting of internal back volume.
    zz[:,2,:]+=1/(1j*W*(rear_volume*1e-9)/(a.RHO*a.C0*a.C0))
 den=1/load;res=np.zeros_like(pp)
 for j,n in enumerate(N):
    if n=='PZT':
        m=mems_matrix(g)
    else:
        m=M[n];R=[rd,rb][j]*DTOL[idx,j,None];A,B,C,D=m[:,0,0],m[:,0,1],m[:,1,0],m[:,1,1]
        # [A B;C D] @ [1 R;0 1] @ nozzle.
        m=np.empty((len(idx),len(F),2,2),complex)
        m[:,:,0,0]=A;m[:,:,0,1]=B+A*R;m[:,:,1,0]=C;m[:,:,1,1]=D+C*R
        m=m@taper(NOZ,[1.8,.9][j],[dd_exit,ba_exit][j])
    A,B,C,D=m[...,0,0],m[...,0,1],m[...,1,0],m[...,1,1]
    q=B+zz[:,j,:]*D;den=den+(A+zz[:,j,:]*C)/q
    res[:,j,:]=pp[:,j,:]/q
 return res/den[:,None,:]
X0=[100,0,4.7,100,680]
def validate_custom():
    h=transfer_custom(BASEG,1.5e7,0,NOM);orig=transfer(1.4,1.5e7,0,NOM,widen_branch=True,damper_tol=DTOL)
    assert np.max(abs(h-orig))/np.max(abs(orig))<1e-9
def pack(d):
 r=np.array([.9,.45,d/2]);best=10
 def con(x):
    xy=x[:-1].reshape(3,2);return np.r_[x[-1]-r-np.linalg.norm(xy,axis=1),[np.linalg.norm(xy[i]-xy[j])-r[i]-r[j]-.4 for i,j in itertools.combinations(range(3),2)]]
 for k in range(6):
    ang=np.arange(3)*2*np.pi/3+k;ini=np.r_[np.c_[np.cos(ang),np.sin(ang)].ravel(),2.5]
    sol=minimize(lambda x:x[-1],ini,method='SLSQP',constraints=[{'type':'ineq','fun':con}],bounds=[(-3,3)]*6+[(.1,4)],options={'ftol':1e-9,'maxiter':200})
    if np.min(con(sol.x))>=-1e-5:best=min(best,sol.fun*2)
 return best
