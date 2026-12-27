"""GFL and GFM on the same power circuit (LC filter + local R load + line + grid).
Space vectors (alpha + j beta), peak values. pwm=True uses real switching at fs."""
import sys
import numpy as np
from numba import njit

VG = 230*np.sqrt(2); W0 = 2*np.pi*50; PR = 1e4; VDC = 700.; FS = 1e4
L = 0.1*230**2/PR/W0; R = 0.01*230**2/PR          # inverter-side filter (user's Lg, Rg)
C = 10e-6; LL = 5e-3; RL = 0.157                    # capacitor, line + grid
RD = 4.                                             # damping resistor in series with C
RV = 1.; WH = 2*np.pi*5                             # transient virtual resistance
MP = 0.005*W0/PR; NQ = 0.05*VG/PR; WF = 2*np.pi*5   # droops, power filter
TAUG = 1e-3                                         # GFL current loop
KPP, KIP = 157.08, 14245.5                          # PLL (normalised)

@njit(cache=True)
def run(gfm, T, dt, pwm, P0, P1, tP, id0, R0, R1, tR, tisl, dw, tw, rv=RV, sag=1., tsag=1e9):
    n = int(T/dt); dec = max(1, int(20e-6/dt)); m = n//dec
    out = np.zeros((m, 10)); ph = np.zeros((m, 6))
    i = 0j; vc = VG+0j; ig = 0j; xi = 0j; il = 0j; th = 0.; pf = 0.; qf = 0.; xp = 0.
    thg = 0.; a = np.exp(2j*np.pi/3); w = W0; pa = 0.; qa = 0.; va_ = 0j; ia_ = 0j; iga = 0j
    if not gfm: i = id0+0j
    for k in range(n):
        t = k*dt
        rl = R1 if t >= tR else R0
        isl = t >= tisl
        thg += dt*(W0 + (dw if t >= tw else 0.)); vg = VG*(sag if t >= tsag else 1.)*np.exp(1j*thg)
        if isl: ig = 0j
        v = (vc+RD*(i-ig))/(1+RD/rl)
        io = ig + v/rl
        rot = np.exp(-1j*th); vd = v*rot; idq = i*rot; iod = io*rot
        s = 1.5*vd*np.conj(iod); p = s.real; q = s.imag
        if gfm:
            pf += dt*WF*(p-pf); qf += dt*WF*(q-qf)
            w = W0 - MP*(pf-(P1 if t >= tP else P0)); E = VG - NQ*qf
            il += dt*WH*(iod-il)                       # slow part of the current
            u = (E - rv*(iod-il))*np.exp(1j*th)        # no PI at all
        else:
            e = vd.imag/VG; xp += dt*KIP*e; w = W0+KPP*e+xp
            ei = id0-idq; xi += dt*R/TAUG*ei
            u = (L/TAUG*ei + xi + vd + 1j*W0*L*idq)*np.exp(1j*th)
        th += dt*w
        # three-phase modulation (sine PWM, limited)
        m0 = max(-1., min(1., 2/VDC*u.real)); m1 = max(-1., min(1., 2/VDC*(u*np.conj(a)).real)); m2 = max(-1., min(1., 2/VDC*(u*a).real))
        if pwm:
            x = (t*FS) % 1.; c = 4*x-1 if x < .5 else 3-4*x
            m0 = 1. if m0 > c else -1.; m1 = 1. if m1 > c else -1.; m2 = 1. if m2 > c else -1.
        uo = 2/3*(m0+m1*a+m2*np.conj(a))*VDC/2
        # semi-implicit plant step
        i += dt/L*(uo-R*i-v)
        if not isl: ig += dt/LL*(v-RL*ig-vg)
        vc += dt/C*(i-ig-v/rl)
        pa += p; qa += q; va_ += vd; ia_ += idq; iga += 1.5*(v*np.conj(ig)).real
        if k % dec == dec-1:
            j = k//dec
            if j < m:
                out[j] = np.array([t, w/2/np.pi, pa/dec, qa/dec, abs(va_)/dec, va_.imag/dec, ia_.real/dec, ia_.imag/dec, abs(i), iga.real/dec])
                for z, y in ((0, v), (3, i)):
                    ph[j, z] = y.real; ph[j, z+1] = (y*np.conj(a)).real; ph[j, z+2] = (y*a).real
            pa = 0.; qa = 0.; va_ = 0j; ia_ = 0j; iga = 0j
    return out, ph

NO = 1e9
RLOAD = lambda P: 1.5*VG**2/P
def island(pwm, dt=1e-6):   # 5 kW load, then 10 kW at 0.6 s
    return run(True, 1.0, dt, pwm, 0., 0., NO, 0., RLOAD(5e3), RLOAD(1e4), .6, 0., 0., NO)
def pstep(pwm, dt=1e-6):    # grid connected, P0 0 -> 5 kW at 0.6 s
    return run(True, 1.2, dt, pwm, 0., 5e3, .6, 0., 1e9, 1e9, NO, NO, 0., NO)
def dip(rv, dt=1e-6):         # 5 kW to the grid, grid voltage -5 % at 0.8 s
    return run(True, 1.2, dt, False, 5e3, 5e3, NO, 0., 1e9, 1e9, NO, NO, 0., NO, rv, .95, .8)
def fstep(gfm, pwm=False, dt=1e-6):  # grid 50 -> 49.9 Hz at 0.8 s
    return run(gfm, 1.6, dt, pwm, 4e3, 4e3, NO, 4e3/1.5/VG, 1e9, 1e9, NO, NO, -2*np.pi*.1, .8)
def loss(gfm, pwm=False, dt=1e-6):   # 5 kW local load, inverter set to 2.5 kW, grid opens at 0.8 s
    return run(gfm, 1.2, dt, pwm, 2.5e3, 2.5e3, NO, 2.5e3/1.5/VG, RLOAD(5e3), RLOAD(5e3), NO, .8, 0., NO)

if __name__ == "__main__":
    def at(o, t, w=.02): return np.round(o[(o[:, 0] > t-w) & (o[:, 0] <= t)][:, 1:].mean(0), 3).tolist()
    print("gains", dict(MP=MP, NQ=NQ, fres=1/2/np.pi/np.sqrt(L*C)))
    print("t: f P Q |V| vq id iq |i| Pgrid")
    for pwm in (sys.argv[1:] == ['pwm'],):
        for name, o, ts in (("island", island(pwm)[0], (.59, 1.)), ("pstep", pstep(pwm)[0], (.59, 1.2)),
                            ("fstep GFM", fstep(True, pwm)[0], (.79, 1.6)), ("fstep GFL", fstep(False, pwm)[0], (.79, 1.6)),
                            ("loss GFM", loss(True, pwm)[0], (.79, 1.2)), ("loss GFL", loss(False, pwm)[0], (.79, 1.0, 1.2))):
            for t in ts: print("pwm" if pwm else "avg", name, t, at(o, t))
            x = o[o[:, 0] > .59]; print("    min/max f", x[:, 1].min().round(3), x[:, 1].max().round(3), "P", x[:, 2].min().round(), x[:, 2].max().round(), "V", x[:, 4].min().round(1), x[:, 4].max().round(1), "Imax", x[:, 8].max().round(1))
