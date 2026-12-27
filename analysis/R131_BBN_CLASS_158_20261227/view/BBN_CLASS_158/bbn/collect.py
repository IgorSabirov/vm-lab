"""Turn the density tables into radiation, event and expansion checks."""
import csv
import json
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parent/'results'
names=['control_control','pulse_A','pulse_B','dust_A','dust_B','radiation_A','radiation_B']
rows=[]
rates=[]
events=[]
C=7/8*(4/11)**(4/3)
controls=json.loads((root/'control_control.json').read_text())
for name in names:
    res=json.loads((root/(name+'.json')).read_text())
    native=json.loads((root/(name+'.native.json')).read_text())
    data=np.genfromtxt(root/(name+'.csv'),delimiter=',',names=True)
    i=int(np.argmin(abs(data['T_MeV']-.158)))
    g=data['rho_gamma'][i]
    rDR=data['rho_dr'][i]/g
    rX=data['rho_X'][i]/g
    ext=name.startswith('pulse')
    initial_X=1. if name.startswith(('dust','radiation')) else 0.
    energy_added=rX+rDR-initial_X
    assert abs(energy_added-(rDR if ext else 0.))<2e-14
    # Independently propagate the last pre-release row to a_star.
    power=3 if name.startswith('dust') else 4
    x_minus=data['rho_X'][i-1]*(data['a'][i-1]/data['a'][i])**power/g
    budget_residual=rX+rDR-x_minus-(rDR if ext else 0.)
    assert abs(budget_residual) < 2.1e-7
    Hplus=data['H_s_inv'][i]
    # Infer the pre-jump Hubble rate from the whole post-jump density and the
    # externally supplied energy. No SM temperature or energy jumps.
    # LINX uses its own reduced-to-natural-unit constants in Hubble().
    from linx import const
    rho_tot=3*float(const.Mpl)**2/(8*np.pi)*(Hplus*float(const.hbar))**2
    Hminus=Hplus*np.sqrt(1-(rDR+rX-x_minus)*g/rho_tot)
    events.append(dict(case=name,T_star_MeV=.158,rho_X_minus_over_gamma=x_minus,
        rho_X_plus_over_gamma=rX,rho_dr_plus_over_gamma=rDR,
        external_energy_over_gamma=rDR if ext else 0.,balance_residual_over_gamma=budget_residual,H_minus_s_inv=Hminus,H_plus_s_inv=Hplus))
    if ext:
        assert abs(Hminus/controls['H_at_release_s_inv'] - 1) < 1e-8
    else:
        assert abs(Hplus/Hminus - 1) < 1e-7
    if rDR:
        comoving=(data['a'][i:]/data['a'][i])**4*(data['rho_dr'][i:]/data['rho_dr'][i])
        assert np.max(abs(comoving-1)) < 1e-13
    dNeff=res['N_eff_rad']-controls['N_eff_rad']
    da=res['N_active']-controls['N_active']
    assert abs(dNeff-res['N_dr']-res['N_X_rel']-da)<3e-12
    assert abs(native['Neff']-res['N_eff_rad'])<1e-8
    D=(data['a'][i]/data['a'][-1])**4*g/data['rho_gamma'][-1]
    if rDR: assert abs(res['N_dr']-rDR*D/C)<1e-10
    check={'case':name,'D':float(D),'N_dr':res['N_dr'],'delta_N_active':da,
           'N_X_rel':res['N_X_rel'],'N_eff':res['N_eff_rad'],'delta_N_eff':dNeff,
           'LINX_Yp':res['LINX']['Yp'],'PRIMAT_native_Yp':native['YPBBN'],
           'LINX_D_H':res['LINX']['D_H'],'PRIMAT_native_D_H':native['DoH'],
           'PRIMAT_matched_Yp':res['PRIMAT']['Yp'],'PRIMAT_matched_D_H':res['PRIMAT']['D_H']}
    if name.startswith('dust'):
        # Nominal present-day CDM budget, assuming stable surviving X and a_0=1.
        check['Omega_X_h2_over_0.120']=float(rX*2.472e-5/.12*(.158/float(const.T0CMB))**4*data['a'][i]**3)
    rows.append(check)
    rates.append(dict(case=name,**res['H_s_inv']))
def write(name,rows):
    with (root/name).open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)
write('results.csv',rows)
write('release.csv',events)
write('expansion.csv',rates)
# Swapping the labels of two free fluids leaves the radiation control invariant.
# Compare with the finer plasma-table integration included in validation.
fine=json.loads((root.parent/'validation/tabulated.json').read_text())
for row in rows:
    assert abs(row['N_eff']-fine[row['case']]['Ntotal']) < 5e-6
assert abs(fine['radiation_A']['Ntotal']-fine['radiation_B']['Ntotal']) < 5e-8
print(json.dumps(rows,indent=2))
