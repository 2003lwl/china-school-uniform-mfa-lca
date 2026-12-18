"""Reproducible audit/calibration; reads extracted JSON inputs and writes JSON/CSV.

No input file or original manuscript is modified. Coefficient estimation uses
five recent years with a fixed, zero-intercept least-squares estimator. A
ten-year training window is reported separately as a window diagnostic.
"""
from pathlib import Path
import argparse, csv, hashlib, json, math, statistics

FIELDS = ['p_adm','p_enr','p_grad','j_adm','j_enr','j_grad','h_adm','h_enr','h_grad']
LABELS = dict(zip(FIELDS,['Primary admissions','Primary enrollment','Primary graduates','Junior secondary admissions','Junior secondary enrollment','Junior secondary graduates','General senior secondary admissions','General senior secondary enrollment','General senior secondary graduates']))
SPEC = {
 'r_PE': ('p_adm','Births six years earlier'),
 'r_PG': ('p_grad','Primary admissions six years earlier'),
 'r_JE': ('j_adm','Primary graduates in the same year'),
 'r_JG': ('j_grad','Junior secondary admissions three years earlier'),
 'r_HE': ('h_adm','Junior secondary graduates in the same year'),
 'r_HG': ('h_grad','General senior secondary admissions three years earlier'),
 'r_PN': ('p_enr','Sum of primary admissions over six years'),
 'r_JN': ('j_enr','Sum of junior secondary admissions over three years'),
 'r_HN': ('h_enr','Sum of general senior secondary admissions over three years'),
}
OLD = dict(zip(SPEC,[1.0718,.9936,.995,.9923,.5835,.9831,.9938,1.0096,.9941]))
CATEGORIES = {
 'summer':dict(c=.7,q=1.5,w=.45,alpha=.45,cotton=.6,pet=.38,other=.02),
 'spring_autumn':dict(c=.7,q=1.5,w=.8,alpha=.35,cotton=.5,pet=.47,other=.03),
 'winter':dict(c=.5,q=1,w=1.2,alpha=.2,cotton=.05,pet=.85,other=.1),
}

def read_inputs(path):
    source = json.loads(path.read_text(encoding="utf-8"))
    birth_rows = source["births"]
    education_rows = source["education"]
    births = {row["year"]: float(row["births"]) for row in birth_rows}
    edu = {row["year"]: {key: float(row[key]) for key in FIELDS} for row in education_rows}
    assert len(births) == len(birth_rows) and len(edu) == len(education_rows)
    assert set(range(2000, 2026)) <= births.keys()
    assert set(range(2005, 2026)) <= edu.keys()
    assert all(value > 0 for value in births.values())
    assert all(value > 0 for row in edu.values() for value in row.values())
    return births, edu, birth_rows, education_rows


def predictor(param,year,births,edu):
    if param=='r_PE':return births[year-6]
    if param=='r_PG':return edu[year-6]['p_adm']
    if param=='r_JE':return edu[year]['p_grad']
    if param=='r_JG':return edu[year-3]['j_adm']
    if param=='r_HE':return edu[year]['j_grad']
    if param=='r_HG':return edu[year-3]['h_adm']
    key,n={'r_PN':('p_adm',6),'r_JN':('j_adm',3),'r_HN':('h_adm',3)}[param]
    return sum(edu[t][key]for t in range(year-n+1,year+1))

def samples(births,edu):
    return [dict(param=p,year=y,x=predictor(p,y,births,edu),y=edu[y][dep])
            for p,(dep,_)in SPEC.items() for y in range(2011,2026)]

def fit(data,start,end):
    coefficients={}
    for p in SPEC:
        rows=[r for r in data if r['param']==p and start<=r['year']<=end]
        if len(rows)!=end-start+1:raise ValueError('Missing fit data '+p)
        coefficients[p]=sum(r['x']*r['y']for r in rows)/sum(r['x']**2 for r in rows)
    return coefficients

def forecast(births,edu,coeff,origin,end=2035):
    b={y:v for y,v in births.items()if y<=origin}
    # Only assumed future births are available after the forecasting origin.
    for y in range(origin+1,end+1):b[y]=b[y-1]*.98
    s={y:dict(v)for y,v in edu.items()if y<=origin}
    for y in range(origin+1,end+1):
        v={}
        v['p_adm']=b[y-6]*coeff['r_PE']
        v['p_grad']=s[y-6]['p_adm']*coeff['r_PG']
        v['j_adm']=v['p_grad']*coeff['r_JE']
        v['j_grad']=s[y-3]['j_adm']*coeff['r_JG']
        v['h_adm']=v['j_grad']*coeff['r_HE']
        v['h_grad']=s[y-3]['h_adm']*coeff['r_HG']
        s[y]=v
        for target,adm,n,p in [('p_enr','p_adm',6,'r_PN'),('j_enr','j_adm',3,'r_JN'),('h_enr','h_adm',3,'r_HN')]:
            v[target]=sum(s[t][adm]for t in range(y-n+1,y+1))*coeff[p]
    return b,s

def mfa(s,start=2020,end=2035):
    rows=[]
    for y in range(start,end+1):
        grade3=s[y-3]['p_adm'];pg=s[y]['p_grad'];jg=s[y]['j_grad'];hg=s[y]['h_grad']
        p=grade3+pg+jg+hg;n=sum(s[y][k]for k in ['p_enr','j_enr','h_enr'])
        eligible=max(n-p,0);supp=eligible*.06*.8
        planned={k:p*v['c']*v['q']*v['w']*.001 for k,v in CATEGORIES.items()}
        extra={k:supp*v['alpha']*v['w']*.001 for k,v in CATEGORIES.items()}
        masses={k:planned[k]+extra[k]for k in CATEGORIES};w=sum(masses.values())
        materials={name:sum(masses[k]*v[name]for k,v in CATEGORIES.items())for name in ['cotton','pet','other']}
        rows.append(dict(year=y,grade3=grade3,p_grad=pg,j_grad=jg,h_grad=hg,P=p,N=n,eligible=eligible,supp=supp,
                         A=sum(planned.values()),U=sum(extra.values()),W=w,**masses,**materials))
    return rows

def metrics(obs,pred):
    errors=[p-o for o,p in zip(obs,pred)]
    return dict(n=len(obs),MAE=statistics.mean(abs(e)for e in errors),RMSE=math.sqrt(statistics.mean(e*e for e in errors)),
                MAPE=statistics.mean(abs(e)/o for e,o in zip(errors,obs)),bias=statistics.mean(errors),
                WAPE=sum(abs(e)for e in errors)/sum(obs))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--population-table',type=Path,default=Path(__file__).with_name('yearbook_population_2025.json'))
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    births,edu,br,er=read_inputs(args.input)
    raw_births=dict(births);raw_edu={y:dict(v)for y,v in edu.items()}
    original_birth_rows=[dict(r)for r in br];original_education_rows=[dict(r)for r in er]
    population=json.loads(args.population_table.read_text(encoding='utf-8'))
    population_by_year={r['year']:r for r in population['rows']}
    overrides={r['year']:r for r in population['birth_overrides']}
    for row in br:
        year=row['year'];row['original_births']=births[year]
        if year in population_by_year:
            p=population_by_year[year]
            reconstructed=(p['population_previous']+p['population_current'])/2*p['birth_rate_per_mille']/1000
            row.update(**p,reconstructed=reconstructed,rate_url=population['rate_source'])
        if year in population['reconstruct_years']:
            value=math.floor(reconstructed+.5)
            row.update(births=value,grade='B (derived from yearbook)',url=population['population_source'],note='Mean beginning- and end-year population multiplied by birth rate, rounded to 10,000 persons. Derived estimate.')
            births[year]=float(value)
        elif year in overrides:
            o=overrides[year];births[year]=float(o['value']);row.update(births=o['value'],grade=o.get('grade','A (official revision)'),url=o['url'],note=o['reason'])
        else:row.update(note='Retain directly reported official count; yearbook-derived estimates differ by rounding on the order of 10,000 persons.')
    for c in population['education_corrections']:
        if abs(edu[c['year']][c['field']]-c['old'])>1e-8:raise ValueError('Correction baseline changed')
        edu[c['year']][c['field']]=c['new']
        for row in er:
            if row['year']==c['year']:row[c['field']]=c['new']
    data=samples(births,edu)
    train5=fit(data,2016,2020);train10=fit(data,2011,2020);final5=fit(data,2021,2025);final10=fit(data,2016,2025)
    _,old_series=forecast(raw_births,raw_edu,OLD,2025);_,final_series=forecast(births,edu,final5,2025)
    _,final10_series=forecast(births,edu,final10,2025)
    old_mass=mfa(old_series);final_mass=mfa(final_series);final10_mass=mfa(final10_series)
    validation=[];metric_rows=[];series_by_model={}
    for name,coeff in [('5-year window',train5),('10-year window',train10)]:
        _,s=forecast(births,edu,coeff,2020,2025);series_by_model[name]=s
    series_by_model['Last-year persistence']={y:dict(edu[2020])for y in range(2021,2026)}
    for name,s in series_by_model.items():
        for key in FIELDS:
            obs=[];pred=[]
            for y in range(2021,2026):
                o=edu[y][key];p=s[y][key];obs.append(o);pred.append(p)
                validation.append(dict(model=name,field=key,label=LABELS[key],year=y,observed=o,predicted=p,error=p-o,APE=abs(p-o)/o))
            metric_rows.append(dict(model=name,field=key,label=LABELS[key],**metrics(obs,pred)))
    # Conditional in-sample fits are explicitly separate from recursive holdout forecasts.
    fit_metrics=[]
    for label,start,end,co in [('5-year training',2016,2020,train5),('10-year training',2011,2020,train10),('Final 5-year refit',2021,2025,final5)]:
        for p,(dep,_)in SPEC.items():
            rr=[r for r in data if r['param']==p and start<=r['year']<=end]
            fit_metrics.append(dict(period=label,param=p,label=LABELS[dep],**metrics([r['y']for r in rr],[r['x']*co[p]for r in rr])))
    # Rolling-origin validation keeps the same 5-year estimator; each origin uses only its past.
    rolling=[]
    for origin in range(2020,2025):
        co=fit(data,origin-4,origin);_,s=forecast(births,edu,co,origin,2025)
        for y in range(origin+1,2026):
            for key in FIELDS:
                rolling.append(dict(origin=origin,horizon=y-origin,year=y,field=key,label=LABELS[key],observed=edu[y][key],predicted=s[y][key]))
    rolling_metrics=[]
    for h in range(1,6):
        for key in FIELDS:
            rr=[r for r in rolling if r['horizon']==h and r['field']==key]
            rolling_metrics.append(dict(horizon=h,field=key,label=LABELS[key],**metrics([r['observed']for r in rr],[r['predicted']for r in rr])))
    # Original coefficients are inspected, not reverse-engineered into a claimed calibration history.
    trace=[]
    for p in SPEC:
        candidates=[]
        for start in range(2011,2021):
            for end in range(start+4,2026):
                rr=[r for r in data if r['param']==p and start<=r['year']<=end]
                for method,value in [('Mean annual ratio',statistics.mean(r['y']/r['x']for r in rr)),('Zero-intercept least squares',fit(data,start,end)[p])]:
                    if abs(round(value,4)-OLD[p])<1e-10:candidates.append(dict(start=start,end=end,method=method))
        trace.append(dict(param=p,old=OLD[p],matching_windows=candidates))
    def summary(rows):
        peak=max(rows,key=lambda r:r['W']);return dict(cumulative=sum(r['W']for r in rows),peak_year=peak['year'],peak_mass=peak['W'],W2035=rows[-1]['W'])
    # Perturbing a withheld education outcome cannot affect the held-out predictions or training coefficients.
    poisoned={y:dict(v)for y,v in edu.items()}
    for y in range(2021,2026):
        for k in FIELDS:poisoned[y][k]*=1.2
    poison_data=samples(births,poisoned)
    assert fit(poison_data,2016,2020)==train5
    assert forecast(births,poisoned,train5,2020,2025)[1]==series_by_model['5-year window']
    for rows in [old_mass,final_mass,final10_mass]:
        for row in rows:
            assert abs(row['A']+row['U']-row['W'])<1e-10
            assert abs(row['cotton']+row['pet']+row['other']-row['W'])<1e-10
    out=dict(input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),births=br,education=er,
             births_original=original_birth_rows,education_original=original_education_rows,population_metadata=population,
             labels=LABELS,spec=SPEC,
             categories=CATEGORIES,old_coeff=OLD,train5=train5,train10=train10,final5=final5,final10=final10,samples=data,
             validation=validation,metrics=metric_rows,fit_metrics=fit_metrics,rolling=rolling,rolling_metrics=rolling_metrics,
             coefficient_trace=trace,old_mass=old_mass,final_mass=final_mass,final10_mass=final10_mass,
             validation_series=[dict(year=y,**v)for y,v in series_by_model['5-year window'].items()],
             production_series=[dict(year=y,**v)for y,v in final_series.items()],
             summaries={n:summary(rows)for n,rows in [('Original model',old_mass),('5-year refit',final_mass),('10-year refit',final10_mass)]},
             tests={'holdout_outcomes_excluded':True,'mass_balance':True})
    (args.output/'analysis.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
    for name,rows in [('calibration_samples',data),('holdout_predictions',validation),('holdout_metrics',metric_rows),('conditional_fit_metrics',fit_metrics),('rolling_predictions',rolling),('rolling_metrics',rolling_metrics),('historical_mfa',old_mass),('annual_mfa',final_mass),('annual_education',out['production_series'])]:
        with (args.output/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps({'summaries':out['summaries'],'train5':train5,'final5':final5,'holdout_metrics':[r for r in metric_rows if r['model']=='5-year window']},ensure_ascii=False,indent=2))

if __name__=='__main__':main()
