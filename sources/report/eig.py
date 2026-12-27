"""Eigenvalues of the grid-connected GFM (averaged model) used to choose RV and the droop."""
import numpy as np
from scipy.optimize import fsolve
from sim import *
def eig(Rv=RV,mp=MP,LL=LL,P0=5e3,wh=WH,wf=WF):
    def f(x):
        i,vc,ig,il=x[0]+1j*x[1],x[2]+1j*x[3],x[4]+1j*x[5],x[6]+1j*x[7];d,pf,qf=x[8:]
        v=vc+RD*(i-ig);s=1.5*v*np.conj(ig);w=W0-mp*(pf-P0);u=VG-NQ*qf-Rv*(ig-il)
        g=[(u-R*i-v)/L-1j*w*i,(i-ig)/C-1j*w*vc,(v-LL*W0/10*ig-VG*np.exp(-1j*d))/LL-1j*w*ig,wh*(ig-il)]
        return np.array([z for q in g for z in(q.real,q.imag)]+[w-W0,wf*(s.real-pf),wf*(s.imag-qf)])
    x=fsolve(f,[10,0,VG,0,10,0,10,0,.05,P0,0.]);J=np.array([(f(x+h)-f(x-h))/2e-4 for h in np.eye(11)*1e-4]).T
    return np.linalg.eigvals(J)
if __name__=="__main__":
    for k in [dict(Rv=r) for r in(0,.5,1,2,4,8)]+[dict(mp=MP*m) for m in(2,4,8,20)]+[dict(LL=l) for l in(.25e-3,.5e-3,1e-3,2e-3,10e-3,30e-3)]:
        e=eig(**k);e=e[np.argsort(-e.real)];print(k,'max',e.real.max().round(2),np.round(e[:6],0).tolist())
