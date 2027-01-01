"""R131 words -> one spin-lowering pulse -> decoupled radiation -> BBN and CLASS.

reference mode reads pinned vm-lab results, re-integrates the PRIMAT nuclear kernel,
and reads the saved LINX trajectory and TT spectrum. Pass --class-bin /path/to/class to recompute TT. Files are cached on disk.
Run: python annni_bbn_bridge.py reference --cache work
live mode requires the pinned native environment and directory layout of vm-lab's
reproductions/BBN_COSMO_20261120 workflow: GITHUB_WORKSPACE with vendor/{linx,primat,class}
and a checkout of the reference vm-lab revision under prior/. Set PYTHONPATH to both
vendor Python repositories. A live output directory must be new.
Run: python annni_bbn_bridge.py live --out new_run --band 6 9 --normalization 0.1
"""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import os
import subprocess
import tempfile
import sys
import urllib.request

import numpy as np
from scipy.integrate import solve_ivp

VM = "d503ee0f1f89c99c8560803dc46277d544ef15ba"
PR = "6f7e5680614fb119d65a6c9c65a292240b27c61e"
RUN = "reproductions/BBN_COSMO_20261120/results/44719756079"
WORDS = {"A":"111111221212222222112121", "B":"111112111121222221222212"}
RAD = (7/8)*(4/11)**(4/3)
T9_MEV = 1e9 / (1.160451812e4 * 1e6)
CALIBRATED = RAD * 1.1375206876538322 / 0.68


def scan(word, band):
    spin = np.array([1 if c=="1" else -1 for c in word])
    delta25 = 2*spin*(25*(np.roll(spin,1)+np.roll(spin,-1))
                     -26*(np.roll(spin,2)+np.roll(spin,-2)))
    energy = -delta25 / 25.0
    selected = (energy>0) & (energy>=band[0]) & (energy<=band[1])
    # One uniformly selected site per original word, at most one successful flip.
    return {"R0":int(sum(delta25==0)), "lines_minus_deltaE_over_J1":dict(Counter(map(str,energy))),
            "emitted_J1_per_cell":float(np.sum(energy[selected])/len(spin))}


def open_kernel_emission(band):
    """Energy per uniformly chosen local flip on each L=8 zero-mode subspace at h=0."""
    bits = 1 << np.arange(8)
    masks = np.arange(256)
    s = 1 - 2 * ((masks[:, None] & bits) != 0).astype(int)
    energy25 = -25 * (s[:, :-1]*s[:, 1:]).sum(axis=1) + 26 * (s[:, :-2]*s[:, 2:]).sum(axis=1)
    levels = {}
    for e in (-77, -27):
        shell = masks[energy25 == e]
        neighbors = shell[:, None] ^ bits
        adjacency = (neighbors[:, :, None] == shell).any(axis=1)
        w, u = np.linalg.eigh(adjacency)
        kernel = u[:, abs(w) < 1e-10]
        assert kernel.shape == (18, 6)
        emitted = (e - energy25[neighbors]) / 25.
        result = {}
        for name, (lo, hi) in [('selected', band), ('broadband', (0., np.inf))]:
            # Local channels add incoherently. For each site the bit flip is injective.
            allowed = (emitted > 0) & (emitted >= lo) & (emitted <= hi)
            mean_energy = np.where(allowed, emitted, 0.).mean(axis=1)
            result[name] = np.linalg.eigvalsh(kernel.T @ (mean_energy[:, None]*kernel)).tolist()
        levels[str(e/25)] = result
    return levels


def cached(cache, name, repo, ref, path):
    target = cache/name
    if not target.exists():
        target.parent.mkdir(exist_ok=True,parents=True)
        data = urllib.request.urlopen(f"https://raw.githubusercontent.com/{repo}/{ref}/{path}",
                                      timeout=90).read()
        target.write_bytes(data)
    return target


def integrate(network, doc, plasma, abc, times, initial):
    hist, rates = doc["history"], doc["rates"]
    species = rates["species"]
    assert species == ["n","p","d","t","He3","a","Li7","Be7"]
    topology = [({0:1},{1:1})]
    rx = rates["reactions"]
    for row in rx:
        topology.append(tuple({species.index(k):v for k,v in row[side].items()}
                              for side in ("reactants","products")))
    kernel = network.NetworkKernels(network.compile_network(topology,len(species)))
    lt,la,lg = [np.log(hist[k]) for k in ("time_s","scale_factor","T_gamma_MeV")]
    grid = np.array(rx[0]["T9"])
    assert grid[-1]==10 and all(np.array_equal(row["T9"],grid) for row in rx)
    table=np.array([row["values"] for row in rx])
    tw,fw,bw = [plasma[k] for k in ("weak_T_MeV","n_to_p_s_inv","p_to_n_s_inv")]
    edge = np.exp(np.interp(np.log(10*T9_MEV),lg[::-1],lt[::-1]))
    bounds = (times[0],edge,times[-1])
    y = initial.copy()
    baryon = [1,1,2,3,3,4,7,7]
    worst = 0.
    for idx,(lo,hi) in enumerate(zip(bounds,bounds[1:])):
        def args_at(elapsed):
            u = np.log(lo+elapsed)
            temp = np.exp(np.interp(u,lt,lg))
            rho = plasma["rho_b_g_cm3"][0]*np.exp(-3*(np.interp(u,lt,la)-la[0]))
            t9 = temp/T9_MEV if idx==0 else min(temp/T9_MEV,10.)
            f = np.zeros(len(rx)) if idx==0 else np.array([np.interp(t9,grid,row,left=0,right=0) for row in table])
            buf = np.empty(2+2*len(rx))
            buf[:2] = [np.interp(temp,tw,fw),np.interp(temp,tw,bw)]
            buf[2::2],buf[3::2] = f, abc[0]*t9**abc[1]*np.exp(abc[2]/t9)*f
            return rho,buf
        rhs=lambda s,y:kernel.rhs(y,*args_at(s))
        jac=lambda s,y:kernel.jacobian(y,*args_at(s))
        for method in ("BDF","Radau"):
            sol=solve_ivp(rhs,(0,hi-lo),y,method=method,jac=jac,rtol=2e-8,atol=2e-14,
                          first_step=1e-10 if idx==0 else 1e-20)
            if sol.success:
                break
        if not sol.success:
            raise RuntimeError(sol.message)
        worst=max(worst,float(np.max(abs(np.asarray(baryon)@sol.y-1))))
        y=sol.y[:,-1]
    assert worst<1e-7 and np.all(y>=0)
    return dict(Yp=float(4*y[5]),D_H=float(y[2]/y[1]),baryon_residual=worst)


def recompute_class(executable, helium, neff, omega, reference_spectrum):
    # Frozen vm-lab cosmology, scalar adiabatic initial conditions, free-streaming DR.
    mass_helium = (4.0026032541 / 4) * helium
    cmb_he = mass_helium / (mass_helium + 1.00782503223 * (1-helium))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        params = dict(H0=67.4, omega_b=omega, omega_cdm=.120, N_ur=neff, N_ncdm=0,
                      YHe=cmb_he, T_cmb=2.7255, tau_reio=.054, n_s=.965, A_s=2.1e-9,
                      output="tCl,pCl", l_max_scalars=2500, root=str(tmp/"spectra_"),
                      headers="yes", format="class")
        ini = tmp/"model.ini"
        ini.write_text("".join(f"{k} = {v}\n" for k,v in params.items()))
        subprocess.run([str(executable.resolve()),str(ini)],cwd=executable.resolve().parent,check=True)
        cl=np.loadtxt(next(tmp.glob("*cl.dat")))
    assert np.array_equal(cl[:,0],reference_spectrum[:,0])
    error=np.max(abs(cl[:,1]-reference_spectrum[:,1])/reference_spectrum[:,1])
    return dict(YHe_input=cmb_he,N_ur_input=neff,D200_TT=float(cl[cl[:,0]==200,1].item()),
                multipoles=len(cl),max_relative_TT_difference=float(error))


def reference(cache, deltas, class_bin):
    network_path=cached(cache,"code/network_builder.py","CyrilPitrou/primat",PR,"primat/network_builder.py")
    raw=network_path.read_bytes()
    blob=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()
    assert blob=="b4a3f4e77cd58e803b22ca542a8833e7c4832c8a"
    module=importlib.util.spec_from_file_location("network_builder",network_path)
    kernel=importlib.util.module_from_spec(module)
    module.loader.exec_module(kernel)
    def file(name,path):
        return cached(cache,name,"IgorSabirov/vm-lab",VM,f"{RUN}/{path}")
    summary=json.loads(file("summary.json","SUMMARY.json").read_text())
    results={}
    for word,delta in deltas.items():
        if abs(delta)<1e-12:
            case="baseline"
        elif abs(delta-1.1375206876538322)<1e-11:
            case="extra"
        else:
            raise ValueError("No matching reference history for this input. Use live mode.")
        def get(name):
            return file(f"{case}/{name}",f"cases/{case}/{name}")
        doc=json.loads(get("canonical.json").read_text())
        with np.load(get("plasma.npz")) as p, np.load(get("rate_parameters.npz")) as rates, np.load(get("linx.npz")) as lin:
            np.testing.assert_allclose(p["rho_extra_MeV4"][0]/p["rho_gamma_MeV4"][0],RAD*delta,atol=3e-12)
            np.testing.assert_allclose(p["p_extra_MeV4"],p["rho_extra_MeV4"]/3,rtol=1e-12)
            pr=integrate(kernel,doc,p,rates["reverse_alpha_beta_gamma"],lin["time_s"],lin["Y"][0])
            y=lin["Y"][-1]
            lx=dict(Yp=float(4*y[5]),D_H=float(y[2]/y[1]))
            late=float(p["Neff"][-1])
        clpath=file(f"{case}/class_cl.dat",f"class/{case}/spectra_00_cl.dat")
        spectrum=np.loadtxt(clpath)
        d200=float(spectrum[spectrum[:,0]==200,1].item())
        check=summary["cases"][case]
        for label,obs in (("linx",lx),("primat",pr)):
            for key in ("Yp","D_H"):
                assert abs(obs[key]/check[label][key]-1)<2e-5
        assert d200==summary["CLASS"][case]["TT_ell200"]
        hist = doc['history']
        h_at_1_mev = np.exp(np.interp(0., np.log(hist['T_gamma_MeV'][::-1]),
                                          np.log(hist['H_s_inv'][::-1])))
        results[word]=dict(reference_case=case,PRIMAT_reintegrated=pr,LINX_archived=lx,
                           CLASS_archived_D200_TT=d200,late_Neff=late,H_s_inv_at_1_MeV=h_at_1_mev)
        if class_bin:
            results[word]["CLASS_recomputed"]=recompute_class(class_bin,lx["Yp"],late,check["omega_b"],spectrum)
    return results


def live(dest, deltas):
    """Use native LINX background and abundances, PRIMAT rate kernel, and CLASS executable."""
    from linx import const
    from primat import network_builder
    ws=Path(os.environ["GITHUB_WORKSPACE"])
    sys.path.insert(0,str(ws/"prior/reproductions/BBN_COSMO_20261120/runtime"))
    import science
    science.ROOT=ws/"prior/analysis/PRIMAT_LINX_BBN_BRIDGE_20261117"
    science.OUT=dest.resolve()
    science.OUT.mkdir(parents=True,exist_ok=False)
    pair=science.Pair()
    results={}
    for word,delta in deltas.items():
        t,a,rg,rn,rx,px,neff,tg,tn,tw,fw,bw=pair.background(delta,None,1.)
        jp=pair.jp
        sol=pair.model(*map(jp.asarray,(rg,rn,rx,px)),a_vec=jp.asarray(a),t_vec=jp.asarray(t),
                       sampling_nTOp=150,rtol=2e-8,atol=2e-12,max_steps=8192,save_history=True)
        times=np.geomspace(float(sol.t0),float(sol.t1),384)
        lin=np.asarray(pair.jax.vmap(sol.evaluate)(jp.asarray(times)))
        # Native LINX returns one series per species.
        if lin.shape==(8,384):
            lin=lin.T
        assert lin.shape==(384,8) and np.isfinite(lin).all()
        q=jp.zeros(len(pair.names))
        tab=pair.net.precompute_rate_tables(q)
        reactions=[]
        for i,(key,reaction) in enumerate(zip(pair.names,pair.net.reactions)):
            info=pair.rxmap[key]
            reactions.append(dict(T9=np.asarray(reaction.T9_vec),values=np.asarray(tab[i]),
                                  reactants=info["reactants"],products=info["products"]))
        abc=np.array([[float(r.alpha),float(r.beta),float(r.gamma)] for r in pair.net.reactions]).T
        doc=dict(history=dict(time_s=t,scale_factor=a,T_gamma_MeV=tg),
                 rates=dict(species=science.SPECIES,reactions=reactions))
        plasma=dict(weak_T_MeV=tw,n_to_p_s_inv=fw,p_to_n_s_inv=bw,rho_b_g_cm3=pair.rho0/a**3)
        pr=integrate(network_builder,doc,plasma,abc,times,lin[0])
        lx=science.yields(lin[-1],pair.cfg)
        cmb=science.cosmology(word,lx["YHe_CMB"],float(neff[-1]),float(const.Omegabh2))
        np.savez_compressed(science.OUT/f"{word}_history.npz",t=t,a=a,Tg=tg,Tnu=tn,rho_dr=rx,p_dr=px)
        results[word]=dict(PRIMAT=pr,LINX=lx,CLASS=cmb,late_Neff=float(neff[-1]))
    return results


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("reference","live","source"))
    cli.add_argument("--class-bin",type=Path,help="in reference mode, rerun this CLASS executable")
    cli.add_argument("--cache",type=Path,default=Path("annni_reference"))
    cli.add_argument("--out",type=Path,default=Path("annni_native_run"))
    cli.add_argument("--band",nargs=2,type=float,default=[6.,9.],metavar=("LOW","HIGH"))
    cli.add_argument("--normalization",type=float,default=CALIBRATED,
                     help="epsilon*n_cell*J1/rho_gamma on the matched initial temperature slice")
    opts=cli.parse_args()
    if not (np.isfinite(opts.normalization) and opts.normalization>=0
            and 0<=opts.band[0]<=opts.band[1] and np.isfinite(opts.band).all()):
        cli.error("Invalid normalization or emission band")
    physics={k:scan(w,opts.band) for k,w in WORDS.items()}
    deltas={k:opts.normalization*v["emitted_J1_per_cell"]/RAD for k,v in physics.items()}
    report=dict(words=WORDS,emission_band_J1=opts.band,normalization=opts.normalization,source=physics,
                LINX_delta_initial=deltas,mode=opts.mode,
                rho_dr_over_rho_gamma_initial={k:RAD*v for k,v in deltas.items()},
                broadband_emitted_J1_per_cell={k:scan(w,(0.,np.inf))['emitted_J1_per_cell'] for k,w in WORDS.items()},
                open_L8_kernel_energy_per_cell_J1=open_kernel_emission(opts.band),
                assumptions=['One uniformly sampled flip per prepared word; a common acceptance probability in band.',
                             'Energy emitted before BBN becomes decoupled massless radiation with adiabatic perturbations.',
                             'The density normalization is externally specified on a post-preparation temperature slice.'],
                provenance=dict(vm_lab_revision=VM,PRIMAT_revision=PR,reference_directory=RUN))
    if opts.mode=="reference":
        report["outputs"]=reference(opts.cache,deltas,opts.class_bin)
    elif opts.mode=="live":
        report["outputs"]=live(opts.out,deltas)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
