"""Reproduce the supplied offline MFA-LCA results. Python 3.10 or later (standard library only)."""
from pathlib import Path
import argparse,sys,subprocess,json,math,shutil,hashlib

BASE=Path(__file__).resolve().parent

def numeric_compare(actual,reference,path,comparisons):
    if isinstance(reference,dict):
        for key,value in reference.items():numeric_compare(actual[key],value,path+'/'+key,comparisons)
    elif isinstance(reference,list):
        if len(actual)!=len(reference):raise ValueError(f'Length differs at {path}')
        for i,(a,b) in enumerate(zip(actual,reference)):numeric_compare(a,b,path+'/'+str(i),comparisons)
    elif isinstance(reference,(float,int)) and not isinstance(reference,bool):
        error=abs(actual-reference)
        if not math.isclose(actual,reference,rel_tol=1e-12,abs_tol=1e-10):
            raise ValueError(f'Numeric result differs at {path}: {actual} != {reference}')
        comparisons.append({'field':path,'expected':reference,'reproduced':actual,'absolute_error':error})
    elif isinstance(reference,bool):
        if actual is not reference:raise ValueError(f'Boolean check differs at {path}')
    # File paths and explanatory metadata are not scientific numeric comparisons.

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=BASE/'rerun',help='Use a new or empty output directory.')
    args=parser.parse_args()
    output=args.output.resolve()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError('Output directory is not empty. Choose another --output path.')
    output.mkdir(parents=True,exist_ok=True)
    inputs=BASE/'data';scripts=BASE/'scripts'
    original={str(p.relative_to(BASE)):hashlib.sha256(p.read_bytes()).hexdigest()
              for folder in (inputs,scripts) for p in folder.iterdir() if p.is_file()}
    steps=[]
    def run(name,*arguments):
        proc=subprocess.run([sys.executable,'-X','utf8',str(scripts/name),*map(str,arguments)],
                            capture_output=True,text=True,encoding='utf8')
        (output/(name+'.log')).write_text(proc.stdout+'\n'+proc.stderr,encoding='utf8')
        steps.append({'script':name,'returncode':proc.returncode})
        if proc.returncode:raise RuntimeError(f'{name} failed; see {output/(name+".log")}')
    run('audit_calibrate.py','--input',inputs/'education_population.json',
        '--population-table',inputs/'yearbook_population_2025.json','--output',output)
    run('report_retirement.py','--results',output)
    shutil.copy2(inputs/'lcia_factors.json',output/'lca_source_outputs.json')
    run('couple_lca.py','--analysis',output/'analysis.json','--lca-input',output/'lca_source_outputs.json','--output',output)
    run('run_joint_checks.py','--inputs',output,'--output',output)
    shutil.copy2(inputs/'threshold_exports.json',output/'threshold_exports.json')
    run('validate_thresholds.py','--inputs',output,'--output',output)
    comparisons=[]
    archived=json.loads((BASE/'results/reference_results.json').read_text(encoding='utf8'))
    for filename,reference in archived.items():
        actual=json.loads((output/filename).read_text(encoding='utf8'))
        for key,value in reference.items():
            numeric_compare(actual[key],value,filename+'/'+key,comparisons)
    for rel,value in original.items():
        if hashlib.sha256((BASE/rel).read_bytes()).hexdigest()!=value:
            raise ValueError(f'Input or script changed during execution: {rel}')
    result={'status':'passed','numeric_fields_compared':len(comparisons),
            'max_absolute_error':max(c['absolute_error'] for c in comparisons),
            'input_and_script_files_unchanged':True,'steps':steps,
            'scope':'Education-cohort calibration, MFA, retirement-node and per-student indicators, fixed-LCIA annual weighting, S3 circularity contrast, joint tests and path-export comparison. No SimaPro solve.',
            'comparison_rule':'Compare the documented scientific numeric fields; descriptive file-path metadata may differ.',
            'comparisons':comparisons}
    (output/'reproduction_verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k!='comparisons'},ensure_ascii=False,indent=2))

if __name__=='__main__':main()
