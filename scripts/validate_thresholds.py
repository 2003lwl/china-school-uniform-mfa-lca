"""Compare new SimaPro path exports with the prior offline response.

Read the four recorded GWP values and their author-supplied parameter mapping.
Parameter-to-sheet mapping was supplied by the authors on 2026-11-23.
"""
from pathlib import Path
import argparse,csv,hashlib,json,math

P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,default=P/'inputs');ap.add_argument('--output',type=Path,default=P/'results');a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=True)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def csvout(name,rows):
    with (a.output/name).open('w',encoding='utf-8-sig',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
src=json.loads((a.inputs/'lca_source_outputs.json').read_text());mass=json.loads((a.inputs/'analysis.json').read_text())['final_mass'];old=json.loads((a.inputs/'joint_results.json').read_text())
raw=a.inputs/'threshold_exports.json'; exports=json.loads(raw.read_text(encoding='utf-8'))
method='ReCiPe 2016 Midpoint (H) V1.03 / World (2010) H'
spec=[('mechanical',.8,'1','C46'),('mechanical',.84,'2','C14'),('reuse',.875,'3','C26'),('reuse',.915,'4','C14')]
def original(group,state,path):return next(c['factors'][path]for c in src['sensitivity_cases']if c['group']==group and c['state']==state)
bm=(original('Mechanical substitution',.5,'mechanical')-original('Mechanical substitution',.9,'mechanical'))/.4
bu=(original('Reuse substitution',.725,'reuse')-original('Reuse substitution',1,'reuse'))/.275
base=src['baseline_factors']
def predicted(path,rate):return base[path]-(bm if path=='mechanical'else bu)*(rate-(.7 if path=='mechanical'else .8))
observed={};paths=[]
for path,rate,sheet,cell in spec:
    row=next(r for r in exports if r['path']==path and r['substitution_rate']==rate)
    assert row['source_sheet']==sheet and row['source_cell']==cell
    assert row['method']==method
    assert ('1 p PS04' if path=='mechanical' else '1 p PS06') in row['product']
    v=row['simapro_export_GWP'];f=predicted(path,rate);e=v-f
    assert abs(e)<1e-7
    observed[path,rate]=v
    paths.append(dict(row,offline_predicted_GWP=f,residual=e,absolute_relative_error_pct=abs(e/f)*100))
observed['mechanical',.9]=original('Mechanical substitution',.9,'mechanical');observed['reuse',.8]=base['reuse']
def weights(s,y):
    r=.2 if s=='S0'else(.3+.02*(y-2030)if s=='S3'and y>2030 else min(.2+.01*(y-2020),.3))
    alpha=src['scenarios'][s]['alpha'];return dict(zip(src['order'],[r*alpha[0],r*alpha[1],r*alpha[2],(1-r)*.8,(1-r)*.2]))
def national(cf):return {s:math.fsum(r['W']*math.fsum(weights(s,r['year'])[p]*cf[p]for p in src['order'])for r in mass)for s in src['scenarios']}
H=math.fsum(r['W']*min(.2+.01*(r['year']-2020),.3)*(.4-5/22)for r in mass)
cases=[];annual=[]
for i,(sm,su)in enumerate([(.8,.8),(.84,.8),(.9,.875),(.9,.915)],1):
    cf=dict(base,mechanical=observed['mechanical',sm],reuse=observed['reuse',su]);result=national(cf)
    off=national(dict(base,mechanical=predicted('mechanical',sm),reuse=predicted('reuse',su)))
    delta=result['S2']-result['S1'];od=off['S2']-off['S1'];near=old['minimal_simapro_checks'][i-1]
    assert abs(od-near['offline_S2_minus_S1'])<1e-10
    assert abs(delta-H*(cf['reuse']-cf['mechanical']))<1e-10
    assert (delta<0)==(od<0)
    cases.append(dict(case=i,mechanical_substitution=sm,reuse_substitution=su,mechanical_CF=cf['mechanical'],reuse_CF=cf['reuse'],mechanical_factor_source='original OFAT, 10 Sensitivity analysis B8'if sm==.9 else'new SimaPro export',reuse_factor_source='original baseline'if su==.8 else'new SimaPro export',window='2020–2035',S1=result['S1'],S2=result['S2'],S2_minus_S1=delta,offline_S2_minus_S1=od,residual=delta-od,lower_GWP='S2'if delta<0 else'S1',ranking_matches=True))
    for r in mass:
        v={s:r['W']*math.fsum(weights(s,r['year'])[p]*cf[p]for p in src['order'])for s in ['S1','S2']}
        annual.append(dict(case=i,year=r['year'],W=r['W'],S1=v['S1'],S2=v['S2'],S2_minus_S1=v['S2']-v['S1']))
result={'new_path_results':paths,'reused_factors':{'mechanical_0.90':observed['mechanical',.9],'reuse_0.80':observed['reuse',.8]},'H':H,'cases':cases,'annual':annual,'checks':{'new_path_result_count':4,'reused_path_factor_count':2,'combination_checks':4,'all_rankings_match':True,'max_path_absolute_error':max(abs(p['residual'])for p in paths),'max_national_difference_error':max(abs(c['residual'])for c in cases),'no_new_nationwide_simapro_solve':True,'baseline_factors_unchanged':True},'source_hashes':{f:sha(a.inputs/f)for f in ['threshold_exports.json','lca_source_outputs.json','analysis.json','joint_results.json']},'parameter_mapping_confirmation':{'date':'2026-11-23','basis':'Author-supplied mapping: sheet 1 mechanical 80%, sheet 2 mechanical 84%, sheet 3 reuse 87.5%, sheet 4 reuse 91.5%. Export headers do not embed these rates.'},'limits':['The workbook contains four numeric GWP exports; mechanical 90% and reuse 80% are reused from the archived prior results.','Sheets 1 and 3 include residual pasted headers; use the export block immediately above each Global warming row. Sheet 3 is partial, but its Total GWP is present.','The export headers do not embed parameter values; correspondence is based on the author-supplied mapping, not inferred from matching predictions.','Path-level SimaPro recalculations are recombined with the unchanged MFA and scenario weights outside SimaPro; no full nationwide joint-model solve or new empirical behavior validation is claimed.']}
(a.output/'threshold_validation.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
csvout('pathway_export_comparison.csv',paths);csvout('near_threshold_cases.csv',cases);csvout('near_threshold_annual.csv',annual)
print(json.dumps({'checks':result['checks'],'cases':cases},ensure_ascii=False,indent=2))
