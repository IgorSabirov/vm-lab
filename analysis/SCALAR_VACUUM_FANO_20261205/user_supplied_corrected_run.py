#!/usr/bin/env python3
"""Execute the user's corrected Flatte/pole/zero-migration snippet verbatim in substance.
All energies and widths are in GeV. This is a numerical toy model, not a QCD fit.
"""
import numpy as np

ph=np.deg2rad(37.4)
gN=np.array([np.sqrt(3),1,np.cos(ph)**2,np.sin(2*ph)/np.sqrt(2)])
gS=np.array([0,-np.sqrt(2),-np.sqrt(2)*np.sin(ph)**2,np.sin(2*ph)])
gG=np.array([np.sqrt(3),2,1,0.])
W0=np.array([gN,gS,gG]); d0=np.array([2,-np.sqrt(2),-2])/np.sqrt(10)
beta=0.5
pairs=[(0.13957,0.13957),(0.49368,0.49368),(0.54786,0.54786),(0.54786,0.95778)]
thr=[m1+m2 for m1,m2 in pairs]

def q_c(z):
    z=complex(z)
    return np.array([np.sqrt((z*z-(m1+m2)**2+0j)*(z*z-(m1-m2)**2+0j))/(2*z) for m1,m2 in pairs])

def Sigma(z,W,kappa):
    q=q_c(z); S=-0.5j*(2*q/z)*np.exp(-q**2/(4*beta**2))*kappa**2
    return W@np.diag(S)@W.T

q=q_c(1.7); rhoF2=(2*q.real/1.7)*np.exp(-q.real**2/(4*beta**2))*(q.real>0)
kappa=np.sqrt(0.65/np.trace(W0@np.diag(rhoF2)@W0.T))
M0g=np.array([[1.40,.05,.10],[.05,1.70,.08],[.10,.08,1.65]])
M0a=np.array([[1.40,.05,.30606602],[.05,1.70,-.40355339],[.30606602,-.40355339,1.65]])

def detF(z,M0,W):
    return np.linalg.det(z*np.eye(3)-M0-Sigma(z,W,kappa))

def pole_fp(guess,M0,W,damp=0.5,iters=3000):
    z=complex(guess)
    for _ in range(iters):
        ev=np.linalg.eigvals(M0+Sigma(z,W,kappa)); zn=ev[np.argmin(abs(ev-z))]
        zn=damp*zn+(1-damp)*z
        if abs(zn-z)<1e-14:
            z=zn; break
        z=zn
    return z

print("thresholds:",[round(t,4) for t in thr]," kappa=%.6f"%kappa)
print("CORRECTED poles (eta-eta' open above 1.5056):")
for guess in (1.35-0.15j,1.55-0.25j,1.76-0.05j):
    z=pole_fp(guess,M0g,W0)
    crossed=[["pipi","KK","etaeta","etaetap"][i] for i in range(4) if z.real>thr[i]]
    print(f"  z={z.real:.6f}{z.imag:+.6f}i  Gamma={-2*z.imag*1000:6.1f} MeV  |det|={abs(detF(z,M0g,W0)):.1e}  crossed={crossed}")
print("  ||Sigma d0||:",np.linalg.norm(Sigma(1.6-0.2j,W0,kappa)@d0))

Uu=np.linalg.svd(d0.reshape(3,1))[0][:,1:]
print("\nZERO MIGRATION (Gamma_aa:=w^Tw, bright block=d0-perp):")
for Eref,label in [(0.80,"only pipi"),(1.06,"pipi+KK"),(1.70,"all four open")]:
    q=q_c(Eref); rhoF2=(2*q.real/Eref)*np.exp(-q.real**2/(4*beta**2))*(q.real>0)
    Gam=kappa**2*(W0@np.diag(rhoF2)@W0.T); H=M0a-0.5j*Gam
    w=kappa*W0[:,0]; Gaa=w@w
    Hb=Uu.T@H@Uu; wb=Uu.T@w
    E0_block=np.trace(Hb)-(wb@Hb@wb)/(wb@wb)
    E0_full=np.trace(H)-(d0@H@d0)-(w@H@w)/Gaa
    Im_pred=-0.5*(np.trace(Gam)-(w@Gam@w)/Gaa)
    print(f"  {label:14s} n_open={int((q.real>0).sum())}: E0_block={E0_block:.6f} E0_full={E0_full:.6f} Im={Im_pred:+.6f}")

print("\neps^2 law: POLE width (self-consistent) vs PROJECTION d0^T Gamma d0:")
Ed=d0@M0a@d0
for eps in (1e-2,1e-3,1e-4):
    r=1-eps; Wc=W0.copy(); Wc[2]=W0[2]*np.array([r,1.0,(r+2)/3,1.0])
    z=pole_fp(Ed-1e-6j,M0a,Wc); Gpole=-2*z.imag
    q=q_c(Ed); rhoF2=(2*q.real/Ed)*np.exp(-q.real**2/(4*beta**2))*(q.real>0)
    Gproj=kappa**2*(d0@Wc@np.diag(rhoF2)@Wc.T@d0)
    print(f"  eps={eps:.0e}: Gamma_pole={Gpole:.4e} (G/eps^2={Gpole/eps**2:.5f})  Gamma_proj={Gproj:.4e} (G/eps^2={Gproj/eps**2:.5f})")
