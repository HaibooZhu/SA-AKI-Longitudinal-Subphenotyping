"""Outcome-blind, aggregate comparison; no mode selected by clinical results."""
from pathlib import Path
import csv
import itertools
import json
import math
import sys
import numpy as np
import pandas as pd

root=Path(sys.argv[1]);batch=sys.argv[2]
analysis_tag=sys.argv[4] if len(sys.argv)>4 else batch
summary=json.loads((root/'analysis'/analysis_tag/'summary.json').read_text())
plan=json.loads((root/'plans'/batch/'batch_plan.json').read_text())
for j in plan['jobs']:
    if 'cohort' not in j:
        sp=json.loads(Path(j['spec']).read_text())
        j.update({k:sp[k] for k in ['cohort','scenario','K']})
tag=sys.argv[3] if len(sys.argv)>3 else batch+'_comparisons'
out=root/'analysis'/tag;out.mkdir(exist_ok=False)
mode_lookup={}
for key,s in summary.items():
    mp=root/'analysis'/(analysis_tag+'_membership')/key/'aggregate.json'
    member=json.loads(mp.read_text()) if mp.exists() else {}
    for mode,d in s['diagnostics'].items():
        if not mode.startswith('local_solution_'):continue
        p=member.get(mode,{})
        qualified=bool(d['enough_chains'] and d['global_parameter_diagnostics_pass']
            and d['minimum_pairwise_ARI']>=.90 and d['minimum_matched_agreement']>=.95)
        info=dict(mode=mode,population_and_agreement_qualified=qualified,
            membership_diagnostics_available=bool(p.get('computed')),
            probability_failed_fraction=p.get('failed_or_noncomputable_fraction'),
            probability_nonfinite_series=p.get('nonfinite_nonconstant'),
            probability_interpretation_required=True,
            eligible_for_qualified_comparison=qualified and bool(p.get('computed')))
        for chain in np.atleast_1d(d['chains']):mode_lookup[key,int(chain)]=info
def job_mode(j):
    return mode_lookup[(f"{j['cohort']}__{j['scenario']}__{j['K']}",int(j['chain']))]
def write_csv(name,rows):
    if not rows:return
    with (out/name).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
competition=[]
for key,s in summary.items():
    case_jobs=[j for j in plan['jobs'] if f"{j['cohort']}__{j['scenario']}__{j['K']}"==key]
    first=next(j for j in case_jobs if (root/'runs'/j['name']/'assignments.csv').exists())
    ids=pd.read_csv(root/'runs'/first['name']/'assignments.csv',usecols=['stay_id']).stay_id
    pop=pd.read_parquet(root/'inputs'/(s['cohort']+'_population.parquet'),columns=['stay_id','patient_id'])
    included=pop.loc[pop.stay_id.isin(ids)]
    assert len(included)==s['admissions'] and included.patient_id.notna().all()
    n=int(included.patient_id.nunique())
    modes={k:v for k,v in s['diagnostics'].items() if k.startswith('local_solution_')}
    for (a,x),(b,y) in itertools.combinations(modes.items(),2):
        delta=abs(x['mean_deviance']-y['mean_deviance'])
        mc=[x.get('deviance_mcse'),y.get('deviance_mcse')]
        se=math.sqrt(sum(v*v for v in mc)) if all(v is not None and math.isfinite(v) for v in mc) else math.nan
        if not (x['enough_chains'] and y['enough_chains'] and x['global_parameter_diagnostics_pass'] and y['global_parameter_diagnostics_pass']):label='unqualified_modes_descriptive_only'
        elif not math.isfinite(se) or se/n>.02:label='insufficient_MC_precision'
        elif delta<=.2*n:label='within_prespecified_competition_margin'
        elif delta<=.2*n+3*se:label='borderline_competition'
        else:label='outside_competition_margin'
        competition.append(dict(case=key,mode_a=a,mode_b=b,admissions=s['admissions'],independent_patients=n,absolute_deviance_difference=delta,
            difference_per_patient=delta/n,difference_per_admission=delta/s['admissions'],combined_MCSE=se,MCSE_per_patient=se/n,
            comparison=label,mode_a_population_diagnostics_pass=x['global_parameter_diagnostics_pass'],
            mode_b_population_diagnostics_pass=y['global_parameter_diagnostics_pass'],
            minimum_mode_chains=min(len(np.atleast_1d(x['chains'])),len(np.atleast_1d(y['chains']))),
            final_competitive_solution_verdict=False))
write_csv('mode_competition.csv',competition)
jobs={}
for j in plan['jobs']:
    if 'cohort' not in j:
        sp=json.loads(Path(j['spec']).read_text())
        j={**j,**{k:sp[k] for k in ['cohort','scenario','K']}}
    p=root/'runs'/j['name'];s=json.loads((p/'status.json').read_text()) if (p/'status.json').exists() else {}
    if s.get('status')=='COMPLETED_SAMPLING_NOT_CONVERGENCE_VERDICT':
        jobs.setdefault((j['cohort'],j['scenario'],j['K']),[]).append(j)
def choose2(x):return x*(x-1)/2
def ari(a,b,k):
    tab=np.bincount((a-1)*k+b-1,minlength=k*k).reshape(k,k)
    tot=choose2(len(a));aa=choose2(tab.sum(1)).sum();bb=choose2(tab.sum(0)).sum()
    ex=aa*bb/tot;den=(aa+bb)/2-ex
    if abs(den)<1e-12:return float(np.array_equal(a[:,None]==a,b[:,None]==b))
    return float((choose2(tab).sum()-ex)/den)
pairwise=[];transitions=[]
for (co,scenario,k),other in jobs.items():
    if scenario=='observed' or scenario.startswith('cv_'):continue
    for a,b in itertools.product(jobs.get((co,'observed',k),[]),other):
        x=pd.read_csv(root/'runs'/a['name']/'assignments.csv')[['stay_id','group']]
        y=pd.read_csv(root/'runs'/b['name']/'assignments.csv')[['stay_id','group']]
        z=x.merge(y,on='stay_id',suffixes=('_main','_sensitivity'),validate='one_to_one')
        if len(z)<2:continue
        main=z.group_main.to_numpy(dtype=int);alt=z.group_sensitivity.to_numpy(dtype=int)
        perms=list(itertools.permutations(range(1,k+1)))
        agreements=[float(np.mean(main==np.array(p)[alt-1])) for p in perms]
        mapping=np.array(perms[int(np.argmax(agreements))]);mapped=mapping[alt-1]
        ma=job_mode(a);mb=job_mode(b)
        row=dict(cohort=co,K=k,sensitivity=scenario,observed_chain=a['chain'],sensitivity_chain=b['chain'],
            **{'observed_'+q:v for q,v in ma.items()},**{'sensitivity_'+q:v for q,v in mb.items()},
            observed_admissions=len(x),sensitivity_admissions=len(y),common_admissions=len(z),
            observed_only=len(x)-len(z),sensitivity_only=len(y)-len(z),ARI=ari(main,alt,k),
            matched_agreement=max(agreements),changed_members=int(np.sum(main!=mapped)),
            eligible_for_qualified_comparison=ma['eligible_for_qualified_comparison'] and mb['eligible_for_qualified_comparison'],
            qualification_required_before_interpretation=True,final_scientific_acceptance=False)
        pairwise.append(row)
        for i,j in itertools.product(range(1,k+1),repeat=2):
            transitions.append({**{q:row[q] for q in ['cohort','K','sensitivity','observed_chain','sensitivity_chain','observed_mode','sensitivity_mode','eligible_for_qualified_comparison']},
                'observed_component':i,'matched_sensitivity_component':j,'admissions':int(np.sum((main==i)&(mapped==j)))})
write_csv('cross_scenario_membership_all_pairs.csv',pairwise)
write_csv('cross_scenario_transitions_all_pairs.csv',transitions)
qualified=[x for x in pairwise if x['eligible_for_qualified_comparison']]
write_csv('cross_scenario_membership.csv',qualified)
write_csv('cross_scenario_transitions.csv',[x for x in transitions if x['eligible_for_qualified_comparison']])
r1=[];reference=root/'r1_reference_01/manifest.json'
if reference.exists():
    refs={x['cohort']:x for x in json.loads(reference.read_text())['cohorts']}
    for (co,scenario,k),js in jobs.items():
        if k!=3 or scenario.startswith('cv_'):continue
        old=pd.read_csv(refs[co]['path'])
        for j in js:
            alternatives=[('posterior_mean',pd.read_csv(root/'runs'/j['name']/'assignments.csv'))]
            p=root/'analysis'/(analysis_tag+'_assignment_rules')/'private_median_labels'/(j['name']+'.csv')
            if p.exists():alternatives.append(('posterior_median',pd.read_csv(p)))
            for rule,new in alternatives:
                z=old.merge(new,on='stay_id',suffixes=('_r1','_new'),validate='one_to_one')
                a=z.group_r1.to_numpy(dtype=int);b=z.group_new.to_numpy(dtype=int)
                agreement=max(float(np.mean(a==np.array(p)[b-1])) for p in itertools.permutations(range(1,k+1)))
                r1.append(dict(cohort=co,scenario=scenario,K=k,chain=j['chain'],assignment_rule=rule,
                    historical_primary_scenario=scenario in ('r1_original','observed'),
                    **job_mode(j),r1_admissions=len(old),new_admissions=len(new),common_admissions=len(z),
                    r1_only=len(old)-len(z),new_only=len(new)-len(z),ARI=ari(a,b,k),matched_agreement=agreement,
                    historical_labels_are_gold_standard=False,selected_using_historical_agreement=False))
write_csv('r1_reference_agreement_all.csv',r1)
write_csv('r1_reference_agreement_qualified.csv',[x for x in r1 if x['eligible_for_qualified_comparison']])
(out/'receipt.json').write_text(json.dumps({'batch':batch,'mode_pairs':len(competition),
 'analysis_tag':analysis_tag,'cross_scenario_chain_pairs':len(pairwise),
 'matched_scenario_comparison_available':bool(pairwise),
 'no_scenario_pairs_is_not_evidence_of_stability':True,
 'qualified_cross_scenario_pairs':len(qualified),'r1_reference_pairs':len(r1),'all_pairs_retained':True,
 'probability_report_does_not_automatically_establish_convergence':True,'patient_data_exported':False,
 'clinical_outcomes_used_to_select_solution':False,'final_scientific_acceptance':False},indent=2)+'\n')
print(json.dumps({'batch':batch,'mode_pairs':len(competition),'cross_scenario_pairs':len(pairwise)}))
