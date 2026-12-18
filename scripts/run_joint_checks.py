"""Small deterministic checks using recorded MFA and LCIA outputs.

Standard library only. No SimaPro solve, probability distribution, material
composition update or nationwide empirical uncertainty interval is implied.
"""
from pathlib import Path
import argparse,csv,hashlib,json,math
from couple_lca import fractions

P=Path(__file__).resolve().parent
def writecsv(path,rows):
 with path.open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def national(mass,cf,src):
 return {s:math.fsum(r['W']*math.fsum(fractions(src,s,r['year'])[p]*cf[p]for p in src['order'])for r in mass)for s in src['scenarios']}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,default=P/'inputs');ap.add_argument('--output',type=Path,default=P/'results');a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
 d=json.loads((a.inputs/'analysis.json').read_text());src=json.loads((a.inputs/'lca_source_outputs.json').read_text());cf=src['baseline_factors'];base=d['final_mass'];bs={r['year']:r for r in base}
 controls=national(base,cf,src)
 expected={'S0':86.27085363339606,'S1':63.87550076482698,'S2':61.25917468031493,'S3':55.86785910925417}
 assert max(abs(controls[s]-v)for s,v in expected.items())<1e-10
 def source_factor(group,state,path):return next(c['factors'][path]for c in src['sensitivity_cases']if c['group']==group and c['state']==state)
 bm=(source_factor('Mechanical substitution',.5,'mechanical')-source_factor('Mechanical substitution',.9,'mechanical'))/.4
 bu=(source_factor('Reuse substitution',.725,'reuse')-source_factor('Reuse substitution',1,'reuse'))/.275
 def tech(sm,su):return dict(cf,mechanical=cf['mechanical']-bm*(sm-.7),reuse=cf['reuse']-bu*(su-.8))
 err=max([abs(tech(sm,.8)['mechanical']-source_factor('Mechanical substitution',sm,'mechanical'))for sm in [.5,.7,.9]]+[abs(tech(.7,su)['reuse']-source_factor('Reuse substitution',su,'reuse'))for su in [.725,.8,1]])
 assert err<1.1e-8
 q0=[1.5,1.5,1];c0=[.7,.7,.5];w0=[.45,.8,1.2];alpha=[.45,.35,.2]
 a0=sum(c*q*w for c,q,w in zip(c0,q0,w0));b0=sum(x*w for x,w in zip(alpha,w0))
 assert abs(a0-1.9125)<1e-12 and abs(b0-.7225)<1e-12
 configs=[('C1','Configuration 1',[1,1,1],.9,.9),('C0','Baseline',[1.5,1.5,1],1,1),('C2','Configuration 2',[2,2,1],1.1,1.1)]
 cases=[];annual=[];massrows={}
 for ident,label,q,cr,wr in configs:
  c=[v*cr for v in c0];w=[v*wr for v in w0];aa=sum(x*y*z for x,y,z in zip(c,q,w));bb=sum(x*y for x,y in zip(alpha,w))
  for lag in [0,.5]:
   cid=ident+('_D0'if lag==0 else'_D50');rr=[]
   for y in range(2021,2036):
    at=bs[y]['A']*aa/a0;prior=bs[y-1]['A']*aa/a0;ut=bs[y]['U']*bb/b0
    current=(1-lag)*at;inflow=lag*prior;wt=current+inflow+ut
    rr.append(dict(year=y,W=wt));annual.append(dict(case=cid,year=y,A_unlagged=at,A_retained=current,A_inflow=inflow,U=ut,W=wt))
    assert min(current,inflow,ut)>=0 and abs(wt-current-inflow-ut)<1e-12
   tot=national(rr,cf,src);pk=max(rr,key=lambda r:r['W']);massrows[cid]=rr
   cases.append(dict(case=cid,configuration=label,q_summer=q[0],q_spring=q[1],q_winter=q[2],coverage_multiplier=cr,weight_multiplier=wr,delay_fraction=lag,window='2021–2035',cumulative_mass=math.fsum(r['W']for r in rr),peak_year=pk['year'],peak_mass=pk['W'],**tot,S1_reduction_pct=100*(1-tot['S1']/tot['S0']),S2_minus_S1=tot['S2']-tot['S1'],S3_minus_S2=tot['S3']-tot['S2']))
   # Delayed planned mass: subtract inflow from 2020 and add outflow after 2035
   # to reconcile this finite common comparison window.
   before=math.fsum(bs[y]['A']*aa/a0+bs[y]['U']*bb/b0 for y in range(2021,2036))
   expected_mass=before+lag*(bs[2020]['A']-bs[2035]['A'])*aa/a0
   assert abs(cases[-1]['cumulative_mass']-expected_mass)<1e-10
   assert tot['S3']<tot['S2']
 grid=[];invariance=[]
 for sm in [.5,.7,.9]:
  for su in [.725,.8,1]:
   f=tech(sm,su);t=national(base,f,src);delta=t['S2']-t['S1']
   h=math.fsum(r['W']*min(.2+.01*(r['year']-2020),.3)*(.4-5/22)for r in base)
   assert abs(delta-h*(f['reuse']-f['mechanical']))<1e-10
   grid.append(dict(mechanical_substitution=sm,reuse_substitution=su,window='2020–2035',mechanical_CF=f['mechanical'],reuse_CF=f['reuse'],S1=t['S1'],S2=t['S2'],S2_minus_S1=delta,lower_GWP='S2'if delta<0 else'S1'))
   for cid,rr in massrows.items():
    v=national(rr,f,src);h2=math.fsum(r['W']*min(.2+.01*(r['year']-2020),.3)*(.4-5/22)for r in rr)
    assert h2>0 and abs(v['S2']-v['S1']-h2*(f['reuse']-f['mechanical']))<1e-10
    assert (v['S2']<v['S1'])==(delta<0)
    invariance.append(dict(case=cid,mechanical_substitution=sm,reuse_substitution=su,H=h2,S2_minus_S1=v['S2']-v['S1']))
 near=[]
 for sm,su in [(.8,.8),(.84,.8),(.9,.875),(.9,.915)]:
  t=national(base,tech(sm,su),src);near.append(dict(mechanical_substitution=sm,reuse_substitution=su,offline_S2_minus_S1=t['S2']-t['S1'],expected_lower_GWP='S2'if t['S2']<t['S1']else'S1',status='Linear response prediction; corresponding pathway export checks are in threshold_validation.json'))
 checks={'baseline_reproduced_max_error':max(abs(controls[s]-v)for s,v in expected.items()),'OFAT_linear_reconstruction_max_error':err,'mass_cases':len(cases),'substitution_grid':len(grid),'substitution_mass_cross_checks':len(invariance),'delayed_window_balance_passed':True,'source_factors_unchanged':True,'simapro_rerun':False,'fixed_feed':src['fixed_feed_kg']}
 summary={'common_window_mass_min':min(r['cumulative_mass']for r in cases),'common_window_mass_max':max(r['cumulative_mass']for r in cases),'common_window_baseline_mass':next(r['cumulative_mass']for r in cases if r['case']=='C0_D0'),'S1_reduction_pct_min':min(r['S1_reduction_pct']for r in cases),'S1_reduction_pct_max':max(r['S1_reduction_pct']for r in cases),'peak_years':sorted(set(r['peak_year']for r in cases)),'S2_lower_than_S1_grid_points':sum(r['lower_GWP']=='S2'for r in grid),'S1_lower_than_S2_grid_points':sum(r['lower_GWP']=='S1'for r in grid),'S3_lower_than_S2_mass_cases':sum(row['S3_minus_S2']<0 for row in cases)}
 data={'cases':cases,'annual':annual,'substitution_grid':grid,'invariance_cross_checks':invariance,'minimal_simapro_checks':near,'checks':checks,'summary':summary,'source_hashes':{n:hashlib.sha256((a.inputs/n).read_bytes()).hexdigest()for n in ['analysis.json','lca_source_outputs.json']},'notes':['Configurations are deterministic joint perturbations using the specified one-factor levels.','Configuration and timing tests use a common 2021–2035 window, accounting for carryover from 2020 and outflow after 2035.','Configuration tests propagate mass changes while holding the reference feed and five pathway LCIA factors fixed.','The nine substitution-grid points combine independent pathway responses deterministically in the offline model.','S3 and S2 share the same circular-path mix; the comparison assesses the further increase in circular utilization during 2031–2035.']}
 (a.output/'joint_results.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
 for name,rows in [('configuration_delay',cases),('configuration_annual_mass',annual),('substitution_grid',grid),('substitution_mass_cross_checks',invariance),('near_threshold_predictions',near)]:writecsv(a.output/(name+'.csv'),rows)
 print(json.dumps({'summary':summary,'checks':checks,'near_threshold_checks':near},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
