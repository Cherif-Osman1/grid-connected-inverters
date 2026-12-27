"""Connection to the grid with a wrong or a right starting angle (averaged dq model, inverter frame). python start.py"""
import numpy as np
from numba import njit
from limit import plt, save, RED, GRY, BLU, VG as E0, W0, MP, NQ, WF, IM, KP
@njit
def run(d, P0, T=1.5, h=2e-6):
    Lg, Rg, Cf, Rd, Ll, Rl = 1.684e-3, .053, 10e-6, 4., 5e-3, .157
    iL = vc = ig = hp = 0j; Pf = Qf = 0.; n = int(T/h); o = np.zeros((n//50, 6))
    for k in range(n):
        v = vc+Rd*(iL-ig); s = 1.5*v*np.conj(ig); w = W0-MP*(Pf-P0)
        us = E0-NQ*Qf-(ig-hp); vh = v+1j*W0*Lg*iL; i = iL+(us-vh)/KP; m = abs(i)
        u = vh+KP*(i*IM/m-iL) if m > IM else us
        if k % 50 == 0: o[k//50] = np.array([k*h, abs(v), abs(iL), s.real, w/2/np.pi, np.degrees(d)])
        iL += h*((u-v-Rg*iL)/Lg-1j*w*iL); dv = h*((iL-ig)/Cf-1j*w*vc); vc += dv
        ig += h*((v-E0*np.exp(-1j*d)-Rl*ig)/Ll-1j*w*ig); hp += h*WF*(ig-hp)
        Pf += h*WF*(s.real-Pf); Qf += h*WF*(s.imag-Qf); d += h*(w-W0)
    return o
if __name__ == "__main__":
    f, ax = plt.subplots(3, 1, figsize=(6.3, 4.8), sharex=True)
    for d, c in ((90, GRY), (0, RED)):
        o = run(np.radians(d), 5e3)
        for t in (0, .7, 1.4999): print(d, o[min(int(t/1e-4), len(o)-1)].round(2))
        for a, j in zip(ax, (2, 4, 5)): a.plot(o[:, 0], o[:, j], color=c, label=f"starting angle {d}°")
    ax[0].set(ylabel="Inductor current\n(A peak)", ylim=(0, 36)); ax[1].set_ylabel("Frequency (Hz)"); ax[2].set(ylabel="Angle δ (°)", xlabel="Time (s)", xlim=(0, 1.5)); ax[0].legend(loc="center right"); save(f, "fig_gfm_start")
