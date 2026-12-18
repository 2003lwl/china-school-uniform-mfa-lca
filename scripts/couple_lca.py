"""MFA–LCA coupling from recorded outputs; standard library only.

No SimaPro solve is claimed. Original per-kg factors are held fixed. Current and historical
scenario rules are applied to their respective series. All annual contributions are recomputed from the audited MFA.
"""
from pathlib import Path
import argparse,csv,json,math
import audit_calibrate as model

def circular_level(case,year):
 if case=='S0':return .2
 if case=='S3'and year>2030:return .3+.02*(year-2030)
 return min(.2+.01*(year-2020),.3)

def fractions(source,case,year):
 r=circular_level(case,year);a=source['scenarios'][case]['alpha']
 return dict(zip(source['order'],[r*a[0],r*a[1],r*a[2],(1-r)*.8,(1-r)*.2]))

def annual(mass,source,factors):
 rows=[]
 for case in source['scenarios']:
  for m in mass:
   beta=fractions(source,case,m['year']);assert abs(sum(beta.values())-1)<1e-12
   q={p:m['W']*beta[p]for p in source['order']};e={p:q[p]*factors[p]for p in source['order']}
   assert abs(sum(q.values())-m['W'])<1e-10
   rows.append(dict(scenario=case,year=m['year'],W=m['W'],r=circular_level(case,m['year']),beta=beta,path_mass=q,path_gwp=e,GWP=sum(e.values())))
 return rows

def totals(rows):return {s:sum(r['GWP']for r in rows if r['scenario']==s)for s in ['S0','S1','S2','S3']}

def csvwrite(path,rows):
 with path.open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--analysis',type=Path,required=True);ap.add_argument('--lca-input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
 d=json.loads(args.analysis.read_text(encoding='utf-8'));src=json.loads(args.lca_input.read_text(encoding='utf-8'));out=args.output;out.mkdir(parents=True,exist_ok=True)
 cf=src['baseline_factors']
 current_scenarios=src['scenarios']
 historical_scenarios=dict(current_scenarios,S3=dict(current_scenarios['S3'],alpha=src['historical_s3_alpha']))
 historical_source=dict(src,scenarios=historical_scenarios)
 assert current_scenarios['S3']['alpha']==current_scenarios['S2']['alpha']
 assert all(scenario['alpha'][2]==0 for scenario in current_scenarios.values())
 old=annual(d['old_mass'],historical_source,cf)
 new=annual(d['final_mass'],src,cf)
 ot,nt=totals(old),totals(new)
 s2_by_year={row['year']:row for row in new if row['scenario']=='S2'}
 s3_by_year={row['year']:row for row in new if row['scenario']=='S3'}
 assert all(s2_by_year[y]['GWP']==s3_by_year[y]['GWP'] for y in s2_by_year if y<=2030)
 s3_effect={
  'cumulative_S3_minus_S2':nt['S3']-nt['S2'],
  'annual':[
   dict(year=y,circularity_S2=s2_by_year[y]['r'],circularity_S3=row['r'],
        additional_circular_mass=row['W']*(row['r']-s2_by_year[y]['r']),
        S3_minus_S2=row['GWP']-s2_by_year[y]['GWP'])
   for y,row in s3_by_year.items() if y>2030
  ],
  'pathway_S3_minus_S2':{
   p:math.fsum(s3_by_year[y]['path_gwp'][p]-s2_by_year[y]['path_gwp'][p] for y in s2_by_year)
   for p in src['order']
  },
 }
 assert abs(math.fsum(s3_effect['pathway_S3_minus_S2'].values())-s3_effect['cumulative_S3_minus_S2'])<1e-10
 archive={int(r['year']):r for r in src['old_national']}
 maxdiff=max(abs(r['GWP']-float(archive[r['year']][r['scenario']+'_10kt_CO2eq']))for r in old)
 assert maxdiff<1e-9,(maxdiff,'Original national GWP was not reproduced')
 summary=[dict(scenario=s,old_GWP=ot[s],new_GWP=nt[s],change=nt[s]-ot[s],relative_change=nt[s]/ot[s]-1,old_reduction_vs_S0=ot['S0']-ot[s],new_reduction_vs_S0=nt['S0']-nt[s],new_reduction_fraction=(nt['S0']-nt[s])/nt['S0'])for s in nt]
 sensitivity=[]
 for ci,c in enumerate(src['sensitivity_cases']):
  if c['group']=='Chemical efficiency':
   continue  # Single-path check only, since current national weights are zero.
  t_old=totals(annual(d['old_mass'],historical_source,c['factors']))
  t_new=totals(annual(d['final_mass'],src,c['factors']))
  assert t_new['S3']<t_new['S2']
  for s in nt:sensitivity.append(dict(case_index=ci,group=c['group'],state=c['state'],scenario=s,old_GWP=t_old[s],new_GWP=t_new[s],new_reduction_vs_S0=t_new['S0']-t_new[s],new_minus_baseline= t_new[s]-nt[s]))
 def param(group,state,key):return next(c['factors'][key]for c in src['sensitivity_cases']if c['group']==group and c['state']==state)
 bm=(param('Mechanical substitution',.5,'mechanical')-param('Mechanical substitution',.9,'mechanical'))/.4
 bu=(param('Reuse substitution',.725,'reuse')-param('Reuse substitution',1,'reuse'))/.275
 invariant=[dict(fixed='Reuse substitution=0.80',parameter='Mechanical substitution',value=.7+(cf['mechanical']-cf['reuse'])/bm),dict(fixed='Reuse substitution=0.725',parameter='Mechanical substitution',value=.7+(cf['mechanical']-(cf['reuse']-bu*(.725-.8)))/bm),dict(fixed='Mechanical substitution=0.90',parameter='Reuse substitution',value=.8+(cf['reuse']-(cf['mechanical']-bm*(.9-.7)))/bu)]
 threshold={}
 for tag,rr in [('old',old),('new',new)]:
  h=sum(r['path_mass']['reuse']for r in rr if r['scenario']=='S2')-sum(r['path_mass']['reuse']for r in rr if r['scenario']=='S1')
  threshold[tag]={'H':h}
 materials=[]
 for label,key in [('old','old_mass'),('new','final_mass')]:
  m=next(r for r in d[key]if r['year']==2026)
  materials.append(dict(version=label,year=2026,W=m['W'],cotton=m['cotton']/m['W'],pet=m['pet']/m['W'],other=m['other']/m['W']))
 rounded=[{k:round(r[k],4)for k in ['cotton','pet','other']}for r in materials]
 assert all(r==src['fixed_feed_kg']for r in rounded),(rounded,src['fixed_feed_kg'])
 pop=[]
 for r in d['births']:
  year=r['year'];b=r['births'];original=r['original_births'];lo=hi=rec=None;compatible_old=compatible_new=None
  if 'population_previous'in r:
   avg=(r['population_previous']+r['population_current'])/2;rate=r['birth_rate_per_mille'];rec=avg*rate/1000
   lo=(avg-.5)*(rate-.005)/1000;hi=(avg+.5)*(rate+.005)/1000
   compatible_old=original+.5>=lo and original-.5<=hi;compatible_new=b+.5>=lo and b-.5<=hi
   assert compatible_new,('Incompatible adopted birth count',year,b,lo,hi)
  pop.append(dict(year=year,original=original,adopted=b,change=b-original,population_previous=r.get('population_previous'),population_current=r.get('population_current'),birth_rate=r.get('birth_rate_per_mille'),reconstructed=rec,rounding_low=lo,rounding_high=hi,original_compatible=compatible_old,adopted_compatible=compatible_new,grade=r['grade'],url=r['url'],note=r['note']))
 # Explicitly separate official inputs from coefficient refitting.
 b_old={r['year']:r['births']for r in d['births_original']};b_new={r['year']:r['births']for r in d['births']}
 e_old={r['year']:{f:r[f]for f in model.FIELDS}for r in d['education_original']};e_new={r['year']:{f:r[f]for f in model.FIELDS}for r in d['education']}
 factorial=[]
 for name,b,e,coeff in [('Original inputs + original coefficients',b_old,e_old,model.OLD),('Original inputs + 5-year refit',b_old,e_old,model.fit(model.samples(b_old,e_old),2021,2025)),('Reconciled inputs + original coefficients',b_new,e_new,model.OLD),('Reconciled inputs + 5-year refit',b_new,e_new,d['final5'])]:
  _,s=model.forecast(b,e,coeff,2025);m=model.mfa(s);peak=max(m,key=lambda r:r['W']);factorial.append(dict(version=name,cumulative=sum(r['W']for r in m),peak_year=peak['year'],peak_W=peak['W'],W2035=m[-1]['W'],r_PE=coeff['r_PE']))
 impact_totals=[]
 for impact in src['impacts']:
  for label,mass,settings in [('historical',d['old_mass'],historical_source),('current',d['final_mass'],src)]:
   ts=totals(annual(mass,settings,impact['factors']))
   for s,v in ts.items():impact_totals.append(dict(version=label,scenario=s,category=impact['category'],unit=impact['unit'],value=v*1e7))
 # Preserve original chemical-efficiency results and show offline residual-transport correction separately.
 chemical_transport=[]
 for eta in [.78,.9,.991081]:
  raw=param('Chemical efficiency',eta,'chemical');residue=1-.5671*eta
  corrected=raw+.0035767817*(residue/.437958-1)
  chemical_transport.append(dict(efficiency=eta,raw_CF=raw,corrected_CF=corrected,
                                 residue_kg=residue,transport_CF_increment=corrected-raw))
 data={'source':src,'baseline_old':old,'baseline_new':new,'summary':summary,'sensitivity':sensitivity,'s3_circularity_effect':s3_effect,'response_slopes':{'mechanical':bm,'reuse':bu},'invariant_thresholds':invariant,'weighted_thresholds':threshold,'materials_2026':materials,'population_verification':pop,'factorial_mfa':factorial,'impact_totals':impact_totals,'chemical_transport':chemical_transport,'checks':{'old_national_max_abs_difference':maxdiff,'same_rounded_2026_feed':True,'population_adopted_rounding_compatible':True,'annual_path_mass_balance':True,'per_kg_factors_unchanged':True,'simapro_rerun':False},'limits':['Reconstructed birth counts are derived from the published rounded yearbook values.','Comparative LCA uses the fixed 2026 reference feed composition.','National mass represents potential management demand.','The 2035 forecast retains a 2% annual decline in future births and the original uniform composition assumptions.']}
 (out/'lca_coupling.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
 current_totals=[dict(scenario=r['scenario'],GWP_10kt_CO2eq=r['new_GWP'],
                      reduction_vs_S0_10kt_CO2eq=r['new_reduction_vs_S0'],
                      reduction_fraction=r['new_reduction_fraction']) for r in summary]
 current_sensitivity=[dict(case_index=r['case_index'],group=r['group'],state=r['state'],
                           scenario=r['scenario'],GWP_10kt_CO2eq=r['new_GWP'],
                           reduction_vs_S0_10kt_CO2eq=r['new_reduction_vs_S0'],
                           change_vs_baseline_10kt_CO2eq=r['new_minus_baseline']) for r in sensitivity]
 current_impacts=[{k:v for k,v in r.items() if k!='version'} for r in impact_totals if r['version']=='current']
 for n,rr in [('birth_count_reconciliation',pop),('input_coefficient_comparison',factorial),('scenario_totals',current_totals),('scenario_sensitivity',current_sensitivity),('cumulative_18_impacts',current_impacts),('chemical_residue_transport',chemical_transport)]:csvwrite(out/(n+'.csv'),rr)
 for label,rr in [('historical',old),('current',new)]:
  flat=[{k:r[k]for k in ['scenario','year','W','r','GWP']}|{f'beta_{p}':r['beta'][p]for p in src['order']}|{f'mass_{p}':r['path_mass'][p]for p in src['order']}|{f'GWP_{p}':r['path_gwp'][p]for p in src['order']}for r in rr]
  csvwrite(out/(('annual_scenario_pathways.csv' if label == 'current' else 'historical_scenario_pathways.csv')),flat)
 print(json.dumps({'summary':summary,'checks':data['checks'],'s3_circularity_effect':s3_effect,'threshold':threshold,'factorial':factorial},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
