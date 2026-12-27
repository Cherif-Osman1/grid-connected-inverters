"""Current limiting: short circuit without a grid (switched) and voltage dip on a grid (averaged). python limit.py"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numba import njit
VG=230*np.sqrt(2);W0=2*np.pi*50;PR=1e4;VDC=700.;FS=1e4;L=.1*230**2/PR/W0;R=.053;C=10e-6;RD=4.;RV=1.;WF=2*np.pi*5
MP=.005*W0/PR;NQ=.05*VG/PR;IOUT=PR/690*np.sqrt(2);IM=1.5*IOUT;ITH=1.2*IOUT;KV=VG/(IM*(IM-ITH));LL=5e-3;RL=.157;KP=5.
@njit
def island_fault(lim,Kp,Imax,RF,RL,t0,t1,T,dt,Td):
    # RF: fault resistance in parallel with the load between t0 and t1. Td: control delay (s)
    n=int(T/dt);out=np.zeros((n//20,7));i=0j;vc=0j;th=0.;pf=0.;qf=0.;il=0j;a=np.exp(2j*np.pi/3)
    nd=int(Td/dt);buf=np.zeros(nd+1,np.complex128)
    for k in range(n):
        t=k*dt;r=RL
        if t0<=t<t1:r=RL*RF/(RL+RF)
        v=(vc+RD*i)/(1+RD/r);io=v/r;rot=np.exp(-1j*th)
        vd=v*rot;ib=i*rot;iod=io*rot;s=1.5*vd*np.conj(iod)
        pf+=dt*WF*(s.real-pf);qf+=dt*WF*(s.imag-qf);w=W0-MP*pf;E=VG-NQ*qf
        il+=dt*WF*(iod-il);u=E-RV*(iod-il)
        if lim:
            z=u-vd-1j*W0*L*ib;ir=ib+z/Kp;m=abs(ir)
            if m>Imax: u=vd+1j*W0*L*ib+Kp*(ir*Imax/m-ib)
        u=u*np.exp(1j*th);th+=dt*w
        if nd>0:
            j=k%nd;uu=buf[j];buf[j]=u;u=uu
        x=(t*FS)%1.;c=4*x-1 if x<.5 else 3-4*x
        q=[u.real,(u*np.conj(a)).real,(u*a).real];g=[1. if 2/VDC*y>c else -1. for y in q]
        uo=2/3*(g[0]+g[1]*a+g[2]*np.conj(a))*VDC/2
        i+=dt/L*(uo-R*i-v);vc+=dt/C*(i-io)
        if k%20==19:
            ph=max(abs(i.real),abs((i*np.conj(a)).real),abs((i*a).real))
            out[k//20]=np.array([t,ph,abs(i),abs(v),s.real,w/2/np.pi,0.])
    return out
@njit
def grid_fault(P0,sat,vi,red,sag,dur,T=2.0,dt=2e-6,t0=.8):
    n=int(T/dt);o=np.zeros((n//10,6));i=0j;vc=0j;ig=0j;th=0.;pf=0.;qf=0.;il=0j;vf=VG
    for k in range(n):
        t=k*dt;vg=VG*(sag if t0<=t<t0+dur else 1.)*np.exp(1j*W0*t);v=vc+RD*(i-ig);rot=np.exp(-1j*th)
        vd=v*rot;ib=i*rot;gd=ig*rot;s=1.5*vd*np.conj(gd);pf+=dt*WF*(s.real-pf);qf+=dt*WF*(s.imag-qf)
        vf+=dt/2e-3*(abs(vd)-vf);p0=P0*(min(1.,vf/(.9*VG)) if red else 1.)
        w=W0-MP*(pf-p0);il+=dt*WF*(gd-il);u=VG-NQ*qf-(gd-il)
        if vi: u-=KV*max(0.,abs(ib)-ITH)*ib
        e=vd+1j*W0*L*ib
        if sat:
            z=ib+(u-e)/KP;m=abs(z)
            if m>IM:u=e+KP*(z*IM/m-ib)
        if abs(u)>400:u*=400/abs(u)
        i+=dt/L*(u*np.exp(1j*th)-R*i-v);vc+=dt/C*(i-ig);ig+=dt/LL*(v-RL*ig-vg);th+=dt*w
        if k%10==9:
            d=th-W0*t;o[k//10]=np.array([t,abs(i),abs(v),s.real,d*180/np.pi,p0])
    return o

RED, BLU, GRY = "#A51C30", "#1F4E9E", "#777777"
plt.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.grid": True, "grid.alpha": .3, "savefig.dpi": 220,
                     "savefig.bbox": "tight", "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.4})
def save(f, n): f.tight_layout(); f.savefig(n+".png"); plt.close(f)
if __name__ == "__main__":
    print("Iout", IOUT, "Imax", IM)
    f, ax = plt.subplots(2, 1, figsize=(6.3, 3.9), sharex=True)
    for lim, c, l in ((False, GRY, "without limiter"), (True, RED, "with limiter")):
        o = island_fault(lim, KP, IM, .5, 1.5*VG**2/5e3, .4, .6, .8, 1e-6, 0.); t = 1e3*(o[:, 0]-.4); k = (t > -40) & (t < 300)
        F = (t >= 0) & (t < 200); g = (t > 150) & (t < 200)
        print(l, "Imax", o[F, 2].max().round(1), "late |i|", o[g, 2].mean().round(1), "V", o[g, 3].mean().round(1), "P", o[g, 4].mean().round(), "after: Vmax", o[(t >= 200), 3].max().round(), "end V", o[-500:, 3].mean().round(1), "f", o[-500:, 5].mean().round(3))
        ax[0].plot(t[k], o[k, 2], color=c, label=l); ax[1].plot(t[k], np.minimum(o[k, 3], 520), color=c)
    ax[0].axhline(IM, color=BLU, ls="--", lw=1); ax[0].text(-36, IM+12, "$I_{max}$ = 30.7 A", color=BLU, fontsize=8)
    ax[0].set_ylabel("Inductor current (A peak)"); ax[0].legend(loc="upper right"); ax[1].set(ylabel="Load voltage (V peak)", xlabel="Time after the start of the short circuit (ms)", xlim=(-40, 300), ylim=(0, 520)); save(f, "fig_gfm_lim")
    f, ax = plt.subplots(3, 1, figsize=(6.3, 4.8), sharex=True)
    for n, a, c in (("none", (0, 0, 0), None), ("sat", (1, 0, 0), GRY), ("sat+VI", (1, 1, 0), None), ("sat+P0", (1, 0, 1), RED), ("all", (1, 1, 1), None)):
        for dur in (.2, .5):
            o = grid_fault(1e4, *map(bool, a), .05, dur); t = 1e3*(o[:, 0]-.8); F = (t >= 0) & (t < 1e3*dur); A = t >= 1e3*dur; bad = np.where(A & (abs(o[:, 3]-1e4) > 1e3))[0]
            print(n, dur, "Ipk", o[F, 1].max().round(1), "after", o[A, 1].max().round(1), "maxd", abs(o[t > 0, 4]).max().round(1), "rec", (t[bad[-1]]-1e3*dur).round() if len(bad) else 0, "endP", o[-500:, 3].mean().round(), "d0", o[(t > -50) & (t < 0), 4].mean().round(1))
            if c and dur == .2:
                k = (t > -50) & (t < 600); l = "saturation alone" if n == "sat" else "saturation and lower $P_0$"
                for j, y in enumerate((o[:, 1], o[:, 3]/1e3, o[:, 4])): ax[j].plot(t[k], y[k], color=c, label=l)
    ax[0].set(ylabel="Current (A peak)", ylim=(0, 40)); ax[0].legend(loc="lower right"); ax[1].set_ylabel("P (kW)"); ax[2].set(ylabel="Angle δ (°)", xlabel="Time after the start of the fault (ms)", xlim=(-50, 600)); save(f, "fig_gfm_sync")
