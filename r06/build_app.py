import pandas as pd,json,sys
from pathlib import Path
R=Path(sys.argv[1]);O=Path(sys.argv[2]);A=Path(sys.argv[3])
p=pd.read_csv(R/'paired_aggregate.csv').assign(wave='Chile-selected',weighting='unweighted')
t=pd.read_csv(R/'transport_aggregate.csv');old=pd.read_csv(O/'prior_waves_clean_comparison.csv').assign(group='all',scenario='clean',weighting='unweighted')
c=pd.read_csv(R/'china_aggregate.csv');s=pd.read_csv(R/'secondary_aggregate.csv');s=s[s.cohort_model.str.startswith('China_')].rename(columns={'cohort_model':'model'}).assign(scenario='clean');s.model=s.model.str.replace('China_','',regex=False);c=pd.concat([c,s]).assign(wave='China-BACE2',weighting='unweighted')
def records(x):return json.loads(x.to_json(orient='records',double_precision=8))
d={'pair':records(p),'transport':records(t),'prior':records(old),'china':records(c),'support':records(pd.read_csv(R/'ensanut_support.csv'))}
(A/'index.html').write_text((A/'index_template.html').read_text().replace('__DATA__',json.dumps(d,separators=(',',':'))))
