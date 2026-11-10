"""Extract only locked historical membership into a new server-private reference."""
from pathlib import Path
import hashlib,json,os
import pandas as pd
os.umask(0o077)
root=Path(os.environ['SAKI_CLUSTER_ROOT'])
out=root/'r1_reference_01';out.mkdir(exist_ok=False)
manifest=json.loads((root/'inputs_manifest.json').read_text())
base=Path(os.environ['SAKI_SOURCE_ROOT'])
paths={'mimic':'01.MIMICIV_SAKI_trajCluster/df_mixAK_fea4_C3.csv',
       'eicu':'03.eICU_SAKI_trajCluster/df_mixAK_fea4_C3_eicu.csv',
       'aumc':'02.AUMCdb_SAKI_trajCluster/df_mixAK_fea3_C3_aumc.csv'}
records=[]
for co,rel in paths.items():
    p=base/rel;sha=hashlib.sha256(p.read_bytes()).hexdigest()
    assert sha==manifest['sources'][str(p)]['sha256']
    a=pd.read_csv(p,usecols=['stay_id','groupHPD']).drop_duplicates()
    assert a.stay_id.is_unique and a.groupHPD.notna().all()
    b=pd.read_csv(p.parent/'sk_survival.csv',usecols=['stay_id','groupHPD'])
    assert b.stay_id.is_unique
    z=a.merge(b,on='stay_id',validate='one_to_one',suffixes=('_a','_b'))
    assert len(z)==len(a)==len(b) and (z.groupHPD_a==z.groupHPD_b).all()
    levels=sorted(a.groupHPD.unique().tolist());assert len(levels)==3
    codes={v:i+1 for i,v in enumerate(levels)}
    a['group']=a.groupHPD.map(codes);dest=out/(co+'_labels.csv')
    a[['stay_id','group']].sort_values('stay_id').to_csv(dest,index=False)
    records.append({'cohort':co,'path':str(dest),'admissions':len(a),
        'source_path':str(p),'source_sha256':sha,'label_column':'groupHPD',
        'crosscheck_source':str(p.parent/'sk_survival.csv'),'crosscheck_all_labels_equal':True,
        'group_sizes':a['group'].value_counts().sort_index().to_dict(),
        'label_levels':[str(v) for v in levels],'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()})
(out/'manifest.json').write_text(json.dumps({'cohorts':records,'old_labels_are_not_gold_standard':True,
    'reference_role':'Historical R1 submitted labels from locked input, not a published or newly validated cohort.',
    'patient_data_exported':False},indent=2)+'\n')
print(json.dumps({'cohorts':records,'patient_data_exported':False}))
