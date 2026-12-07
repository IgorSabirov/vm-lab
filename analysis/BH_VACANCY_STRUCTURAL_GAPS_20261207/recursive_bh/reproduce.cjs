// Node.js, standard library only. Summary checks, not simulations.
const fs=require("node:fs"),path=require("node:path");
function audit(d){
 const checks=[],check=(id,pass,detail=null)=>checks.push({id,pass:Boolean(pass),detail}),near=(a,b,t)=>Math.abs(a-b)<=t,rel=(a,b)=>Math.abs(a-b)/Math.abs(b),g=d.gravity;
 check("central_six_no_detection",g.single_spheres.length===6&&g.single_spheres.every(r=>r.exit_code===0&&r.last_sample===24&&r.event_count===0&&r.minimum_sampled_fd_margin>0));
 const wide=g.isolated_wide_depression.find(r=>r.dx===0.005&&r.box===40&&r.smoothing===0);
 check("wide_future_capture",wide.event_count>0&&wide.first.theta_in<0&&wide.first.theta_in_fd<0&&wide.last.interior_nodes>wide.first.interior_nodes);
 const wideErrors={time:wide.first.t,R:wide.first.R,initial_excess:wide.initial_mass_excess_at_R_near_12,fd_relative:rel(wide.first.R_fd,wide.first.R),integral_relative:rel(wide.first.integrated_twogm,wide.first.R),nodes:[wide.first.interior_nodes,wide.last.interior_nodes]};
 check("wide_independent_diagnostics_agree_0.1percent",wideErrors.fd_relative<0.001&&wideErrors.integral_relative<0.001,wideErrors);
 const threshold=g.threshold_tests.map(t=>{
  const [p,a,b]=t.tags.map(k=>g.threshold_records[k]);
  const captured=p.event_count>0&&p.last?.theta_in<0&&p.last?.theta_in_fd<0&&p.last?.interior_nodes>1;
  const noEvent=r=>r.exit_code===0&&r.last_sample>=24&&r.event_count===0&&r.minimum_sampled_fd_margin>0;
  const profileMatched=JSON.stringify(p.annuli[0])===JSON.stringify(a.annuli[0])&&JSON.stringify(p.annuli[1])===JSON.stringify(b.annuli[0]);
  return {parameters:t.parameters,dx:t.dx,box:t.box,smoothing:t.smoothing,profileMatched,captured,alone:[noEvent(a),noEvent(b)],events:[p.event_count,a.event_count,b.event_count],initial_excess:[p,a,b].map(r=>r.initial_mass_excess_at_R_near_12),initial_R:[p,a,b].map(r=>r.initial_radius_used),pair_first_t:p.first?.t??null,pair_R:p.first?.R??null,pair_mass:p.mass_AH_v2_over_M??null,pair_background_mass:p.mass_FLRW_same_R_v2_over_M??null,last_theta_minus:p.last?.theta_in??null,last_nodes:p.last?.interior_nodes??null,last_fd_relative:p.last?rel(p.last.R_fd,p.last.R):null,last_mass_integral_relative:p.last?rel(p.last.integrated_twogm,p.last.R):null,late_constraints:[p,a,b].map(r=>r.max_sampled_gamma_constraint_x_le_16)};
 });
 check("exact_parent_profiles_all_triplets",threshold.length===12&&threshold.every(r=>r.profileMatched));
 const pairs=threshold.filter(r=>r.dx===0.005&&r.parameters[2]===0.47&&r.parameters[3]===0.65);
 check("two_fine_collective_outcome_changes",pairs.length===2&&pairs.every(r=>r.captured&&r.alone.every(Boolean)&&r.last_fd_relative<0.001&&r.last_mass_integral_relative<0.001));
 const first=pairs.find(r=>r.parameters[1]===7.55);
 check("initial_excess_not_sufficient",first.initial_R.every(r=>near(r,12,1e-6))&&first.initial_excess[2]>first.initial_excess[0],first.initial_excess);
 check("flrw_subtracted_mass_not_capture_criterion",first.pair_mass<first.pair_background_mass,{m:first.pair_mass,background:first.pair_background_mass});
 const earlier=threshold.find(r=>r.dx===0.005&&r.parameters[2]===0.55);
 check("stronger_pair_is_not_two_subthreshold_controls",earlier.captured&&earlier.events[1]>0&&!earlier.alone[0]&&earlier.alone[1]);
 const free=d.transfer.catalog.filter(r=>r.tag.endsWith("-free"));
 check("all_free_continuations_two_walls",free.length===4&&free.every(r=>r.min_count===2&&r.max_count===2&&r.max_postcut_abs_work===0));
 const f200=free.find(r=>r.dx===0.04&&r.end===200),full=d.transfer.catalog.find(r=>r.tag==="dx0.04-g20-mu0.4-full");
 check("free_t200_separate_from_full_trajectory",f200.wall_end>100&&full.wall_end>100&&Math.abs(full.wall_end-f200.wall_end)>1,{free:f200.wall_end,full:full.wall_end,delta:full.wall_end-f200.wall_end});
 const widths=free.filter(r=>r.g===28).map(r=>({mu:r.mu,measured:r.measured_rest_width,reference:1/r.mu,relative_error:rel(r.measured_rest_width,1/r.mu)}));
 check("width_tracks_prespecified_B_scale",widths.length===2&&widths.every(r=>r.relative_error<0.01),widths);
 const c=d.cantor.spectral.map(r=>{const n=r.n,D=2**n;return {n,D_before:D*(D-1),D_after:D-1,kernel:(D-1)**2,gap:r.gap,g_eq:r.g_eq,I_eq:r.I_eq,S:r.S,formula_ok:r.zero_dark_dim===D-1&&near(r.gap,(1+3**(1-n))/2,1e-12)&&near(r.g_eq**4*r.S,4,1e-12)&&near(r.I_eq,2*Math.sqrt(r.S),1e-12)&&near(r.I_before_fixed_g,2*r.S,1e-12)&&r.I_after_fixed_g===2}});
 check("cantor_all_20_spectral_rows_and_dimensions",c.length===20&&c.every(r=>r.formula_ok&&r.D_before===r.D_after+r.kernel),c[c.length-1]);
 const rotation=w=>w.map((_,i)=>w.slice(i).concat(w.slice(0,i)).join("")).sort()[0];
 const I=w=>{const n=w.length,starts=w.map((x,i)=>n>1&&x===1&&w[(i+1)%n]===2),ends=w.map((_,i)=>starts[(i+n-1)%n]);const start=ends.indexOf(false),out=[];for(let k=0;k<n;k++){const i=(start+k)%n;if(starts[i]){out.push(3);k++}else if(w[i]===3)out.push(1,2);else out.push(w[i])}return out};
 const Q=(w,dir)=>w.map((x,i)=>(x&2)|(w[(i+dir+w.length)%w.length]&1)),F=w=>Q(I(w),1),B=w=>I(Q(w,-1));
 let inv=0;const sequences=d.add.words.map((w,j)=>{const lens=[w.length];let x=w;for(let t=0;t<5;t++){const y=F(x);if(rotation(B(y))===rotation(x))inv++;x=y;lens.push(x.length)}return {word:w,lengths:lens,expected:d.add.lengths[j]}});
 check("add_six_length_sequences_and_cyclic_inverse",sequences.every(s=>JSON.stringify(s.lengths)===JSON.stringify(s.expected))&&inv===30,{sequences,cyclic_inverse_count:inv});
 let x=[3],y=[3],fMismatch=0,bMismatch=0;for(let t=0;t<=1000;t++){if(x.length!==Math.ceil((1+Math.sqrt(1+8*t))/2))fMismatch++;x=F(x)}for(let t=0;t<=100;t++){if(y.length!==1+t)bMismatch++;y=B(y)}
 check("add_exact_length_orbit",fMismatch===0&&bMismatch===0,{forward_samples:1001,backward_samples:101,fMismatch,bMismatch});
 const t=d.reported_source_contrast;check("stress_not_fixed_by_energy_and_flux",near(t.Tkk[0]-t.Tkk[1],1/4,1e-12)&&near(t.Txx[0]-t.Txx[1],1/4,1e-12)&&t.Tkk.every((v,i)=>near(v,t.T00-2*t.T0x+t.Txx[i],1e-12)));
 return {schema:"recursive-bh-synthesis-check-v1",status:checks.every(r=>r.pass)?"POSTPROCESSING_CHECKS_PASS":"POSTPROCESSING_CHECKS_FAIL",scientific_acceptance:false,new_physical_evolutions:0,checks,threshold,derived:{wide:wideErrors,transfer_widths:widths,cantor:c,add:sequences,free200:{free:f200.wall_end,full:full.wall_end}},limitations:["Archived summaries, not raw solver reruns or a new numerical-convergence theorem.","Concentric layers; finite times, cosmological background and nonmonotone areal radius; event horizon not established.","Cantor projection is not unitary population transfer or a GR horizon.","ADD uses prescribed cyclic rules, no physical metric/quantization map.","B field and its scale prespecified; no joint gravitational model."]};
}
const input=JSON.parse(fs.readFileSync(process.argv[2]||path.join(__dirname,"INPUTS.json"),"utf8"));
const result=audit(input);
console.log(JSON.stringify(result,null,2));
if(result.status!=="POSTPROCESSING_CHECKS_PASS")process.exitCode=1;
