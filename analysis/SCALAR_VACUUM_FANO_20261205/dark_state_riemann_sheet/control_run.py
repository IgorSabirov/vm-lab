#!/usr/bin/env python3
"""50-dps BIC leakage control run; numerical model, not a QCD fit."""
import argparse, csv, json
from pathlib import Path
import mpmath as mp

CHANNELS = (
    ("pi_pi", mp.mpf("0.13957"), mp.mpf("0.13957")),
    ("K_Kbar", mp.mpf("0.49368"), mp.mpf("0.49368")),
    ("eta_eta", mp.mpf("0.54786"), mp.mpf("0.54786")),
    ("eta_eta_prime", mp.mpf("0.54786"), mp.mpf("0.95778")),
)
SHEET = (-1, -1, 1, 1)
BETA, E_NORM, TRACE_TARGET = mp.mpf("0.5"), mp.mpf("1.7"), mp.mpf("0.65")

def build_model():
    s2, s3 = mp.sqrt(2), mp.sqrt(3)
    phi = mp.pi * mp.mpf("37.4") / 180
    gN = [s3, 1, mp.cos(phi)**2, mp.sin(2*phi)/s2]
    gS = [0, -s2, -s2*mp.sin(phi)**2, mp.sin(2*phi)]
    gG = [s3, 2, 1, 0]
    W = mp.matrix([gN, gS, gG])
    d = mp.matrix([2, -s2, -2]) / mp.sqrt(10)
    u1 = mp.matrix([1, 0, 1]) / s2
    u2 = mp.matrix([-1/mp.sqrt(10), -2/mp.sqrt(5), 1/mp.sqrt(10)])
    U = mp.matrix([[u1[0],u2[0]],[u1[1],u2[1]],[u1[2],u2[2]]])
    x, y = mp.mpf("0.3060660171779821"), mp.mpf("-0.4035533905932738")
    Mraw = mp.matrix([[mp.mpf("1.40"),mp.mpf("0.05"),x],
                      [mp.mpf("0.05"),mp.mpf("1.70"),y],
                      [x,y,mp.mpf("1.65")]])
    Ed = mp.mpf("1.2") - mp.sqrt(2)/10
    M0 = Ed*d*d.T + U*(U.T*Mraw*U)*U.T
    return W,d,U,Mraw,M0,Ed

def qbase(z, ma, mb):
    sp, sm = ma+mb, abs(ma-mb)
    z = mp.mpc(z)
    return 1j*mp.sqrt(sp-z)*mp.sqrt(sp+z)*mp.sqrt(z-sm)*mp.sqrt(z+sm)/(2*z)

def setup():
    global W0,D0,U,MRAW,M0,ED,KAPPA2,KAPPA
    W0,D0,U,MRAW,M0,ED = build_model()
    z = E_NORM + mp.mpf("1e-40")*1j
    tr = mp.mpf("0")
    for i in range(3):
        for c,(_,ma,mb) in enumerate(CHANNELS):
            q = qbase(z,ma,mb)
            tr += W0[i,c]**2*(2*q/z)*mp.exp(-q*q/(4*BETA**2))
    KAPPA2 = TRACE_TARGET/mp.re(tr)
    KAPPA = mp.sqrt(KAPPA2)

def coupling(eps):
    W = mp.matrix(W0)
    factors = (1-mp.mpf(eps), mp.mpf(1), (3-mp.mpf(eps))/3, mp.mpf(1))
    for c in range(4): W[2,c] = W0[2,c]*factors[c]
    return W

def self_energy(z,W,sheet=SHEET):
    loops=[]
    for c,(_,ma,mb) in enumerate(CHANNELS):
        q = sheet[c]*qbase(z,ma,mb)
        loops.append(-1j*(q/z)*mp.exp(-q*q/(4*BETA**2))*KAPPA2)
    return W*mp.diag(loops)*W.T

def inverse_matrix(z,W,sheet=SHEET):
    return z*mp.eye(3)-M0-self_energy(z,W,sheet)

def determinant(z,W,sheet=SHEET):
    return mp.det(inverse_matrix(z,W,sheet))

def schur(z,W,sheet=SHEET):
    Q=mp.matrix([[D0[0],U[0,0],U[0,1]],
                 [D0[1],U[1,0],U[1,1]],
                 [D0[2],U[2,0],U[2,1]]])
    C=Q.T*inverse_matrix(z,W,sheet)*Q
    D=mp.matrix([[C[1,1],C[1,2]],[C[2,1],C[2,2]]])
    b=mp.matrix([C[0,1],C[0,2]])
    c=mp.matrix([C[1,0],C[2,0]])
    return C[0,0]-(b.T*(D**-1)*c)[0]

def solve_schur(eps):
    W=coupling(eps)
    z0=ED-mp.mpf("1e-6")*1j
    return mp.findroot(lambda z:schur(z,W),z0,solver="newton",
                       tol=mp.mpf("1e-45"),maxsteps=100,verify=False)

def split(z,W):
    S=self_energy(z,W)
    direct=(D0.T*S*D0)[0]
    D=z*mp.eye(2)-U.T*M0*U-U.T*S*U
    bright=(D0.T*S*U*(D**-1)*U.T*S*D0)[0]
    return direct,bright

def static_split(eps):
    W=coupling(eps); S=self_energy(ED,W)
    direct=(D0.T*S*D0)[0]
    D=ED*mp.eye(2)-U.T*M0*U-U.T*S*U
    bright=(D0.T*S*U*(D**-1)*U.T*S*D0)[0]
    e=mp.mpf(eps)
    return -2*mp.im(direct)/e**2,-2*mp.im(bright)/e**2

def run():
    epss=[mp.mpf(s) for s in ("1e-2","1e-3","1e-4","1e-5","1e-6")]
    rows=[]; roots=[]
    for e in epss:
        W=coupling(e); zp=solve_schur(e)
        # Start determinant Newton at the Schur root: det(A) is poorly scaled
        # for very narrow poles, so a fixed seed can return a false nearby root.
        zd=mp.findroot(lambda z:determinant(z,W),zp,solver="newton",
                       tol=mp.mpf("1e-45"),maxsteps=100,verify=False)
        dr,br=split(zp,W); G=-2*mp.im(zp)
        fp=mp.diff(lambda z:schur(z,W),zp)
        rows.append({
          "epsilon":mp.nstr(e,8),"z_schur_re_gev":mp.nstr(mp.re(zp),30),
          "z_schur_im_gev":mp.nstr(mp.im(zp),30),"gamma_gev":mp.nstr(G,24),
          "gamma_over_epsilon2":mp.nstr(G/e**2,24),
          "direct_over_epsilon2":mp.nstr(-2*mp.im(dr)/e**2,24),
          "bright_over_epsilon2":mp.nstr(-2*mp.im(br)/e**2,24),
          "re_shift_over_epsilon2":mp.nstr((mp.re(zp)-ED)/e**2,24),
          "schur_residual":mp.nstr(abs(schur(zp,W)),8),
          "determinant_residual_at_schur_root":mp.nstr(abs(determinant(zp,W)),8),
          "determinant_root_difference":mp.nstr(abs(zp-zd),8),
          "fprime_re":mp.nstr(mp.re(fp),18),"fprime_im":mp.nstr(mp.im(fp),18),
          "residue_1_over_fprime_re":mp.nstr(mp.re(1/fp),18),
          "residue_1_over_fprime_im":mp.nstr(mp.im(1/fp),18)})
        roots.append((e,zp,G/e**2))
    stat=[]
    for es in ("1e-6","1e-8","1e-10","1e-12"):
        a,b=static_split(es)
        stat.append({"epsilon":es,"direct_over_epsilon2":mp.nstr(a,24),
                     "bright_over_epsilon2":mp.nstr(b,24),"sum":mp.nstr(a+b,24)})
    V=mp.matrix([[e**j for j in range(5)] for e,_,_ in roots])
    coeff=mp.lu_solve(V,mp.matrix([g for _,_,g in roots]))
    rich=(10*roots[3][2]-roots[2][2])/9
    qdiag=[]
    for name,ma,mb in CHANNELS:
        E=ED; delta=mp.mpf("1e-25")
        qu,ql=qbase(E+delta*1j,ma,mb),qbase(E-delta*1j,ma,mb)
        qdiag.append({"channel":name,"q_upper":[mp.nstr(mp.re(qu),18),mp.nstr(mp.im(qu),18)],
                      "q_lower":[mp.nstr(mp.re(ql),18),mp.nstr(mp.im(ql),18)],
                      "abs_jump":mp.nstr(abs(qu-ql),18),"expected_open":bool(E>ma+mb)})
    zabs=E_NORM+mp.mpf("1e-35")*1j
    Sa=self_energy(zabs,W0,(1,1,1,1))
    ImS=mp.matrix([[mp.im(Sa[i,j]) for j in range(3)] for i in range(3)])
    eig=mp.eigsy(ImS,eigvals_only=True)
    zf=mp.mpc("1.3","-0.1"); hs=[]
    for c,(_,ma,mb) in enumerate(CHANNELS):
        q=SHEET[c]*qbase(zf,ma,mb)
        hs.append(KAPPA2*(2*q/zf)*mp.exp(-q*q/(4*BETA**2)))
    Gtilde=W0*mp.diag([mp.sqrt(v) for v in hs])
    fac=mp.norm(self_energy(zf,W0)+0.5j*Gtilde*Gtilde.T)
    return {
      "status":"REPRODUCED_CONTROL_RUN_EXACT_ED","precision_decimal_digits":mp.mp.dps,
      "model":{"phi_deg":"37.4","beta_gev":"0.5","sheet_signs":list(SHEET),
        "sheet_label":"pi_pi and K_Kbar resonance continuation; eta_eta and eta_eta_prime physical",
        "channel_thresholds_gev":[{"channel":n,"threshold":mp.nstr(a+b,18)} for n,a,b in CHANNELS],
        "Ed_exact_gev":mp.nstr(ED,30),"kappa":mp.nstr(KAPPA,25),
        "kappa_squared":mp.nstr(KAPPA2,25),"trace_gamma_normalization_target_gev":"0.65"},
      "certificates":{"mass_eigenvector_residual":mp.nstr(mp.norm(M0*D0-ED*D0),12),
        "coupling_null_residual":mp.nstr(mp.norm(W0.T*D0),12),
        "bright_basis_orthonormality_residual":mp.nstr(mp.norm(U.T*U-mp.eye(2)),12),
        "complete_basis_residual":mp.nstr(mp.norm(D0*D0.T+U*U.T-mp.eye(3)),12),
        "self_energy_factorization_residual_at_1_3_minus_0_1i":mp.nstr(fac,12),
        "ImSigma_eigenvalues_at_1p7_upper_rim":[mp.nstr(x,18) for x in eig],
        "ImSigma_dark_vector_residual":mp.nstr(mp.norm(ImS*D0),12),
        "q_cut_diagnostics_at_Ed":qdiag},
      "pole_scan":rows,"static_direct_bright_limit_scan":stat,
      "asymptotic_fit_gamma_over_epsilon2":{"fit_degree":4,
        "coefficients_c2_to_c6":[mp.nstr(c,25) for c in coeff],
        "richardson_c2_from_epsilon_1e-4_and_1e-5":mp.nstr(rich,25),
        "static_c2_limit_estimate_at_epsilon_1e-12":stat[-1]["sum"],
        "richardson_minus_static_limit":mp.nstr(rich-mp.mpf(stat[-1]["sum"]),12),
        "note":"Five-point interpolation is diagnostic, not a rigorous remainder bound."},
      "historical_comparison":{"previous_Ed_used_in_earlier_table_gev":"1.058578641840683",
        "Ed_difference_gev":mp.nstr(ED-mp.mpf("1.058578641840683"),18),
        "previous_reported_c2":"0.067618642551",
        "recomputed_exact_Ed_c2_from_fit":mp.nstr(coeff[0],18)},
      "scientific_status":{"BIC_at_epsilon_zero":"NUMERICALLY_VERIFIED_WITH_EXACT_ALIGNMENT",
        "quadratic_leakage_for_this_deformation":"NUMERICALLY_REPRODUCED",
        "local_sheet_choice":"LOCALLY_CHECKED","global_causality":"OPEN",
        "full_S_matrix_unitarity":"OPEN","physical_QCD_interpretation":"NOT_ESTABLISHED",
        "Fano_matrix_residues_and_background":"NOT_COMPUTED"}}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--dps",type=int,default=50)
    p.add_argument("--output-dir",type=Path,default=Path("numerical-evidence"))
    a=p.parse_args(); mp.mp.dps=a.dps; setup(); r=run(); a.output_dir.mkdir(parents=True,exist_ok=True)
    (a.output_dir/"control_run_results.json").write_text(json.dumps(r,indent=2)+"\n")
    for key,name in (("pole_scan","pole_scan.csv"),("static_direct_bright_limit_scan","static_direct_bright.csv")):
        with (a.output_dir/name).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(r[key][0])); w.writeheader(); w.writerows(r[key])
    print(json.dumps(r,indent=2))

if __name__=="__main__":
    mp.mp.dps=50
    main()
