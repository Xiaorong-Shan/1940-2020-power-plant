"""Build manuscript Figure S7 with the harmonized Figure 3 county concentrations and population weights."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
data=root/'data'
county=pd.read_csv(data/'Figure3_counties.csv',dtype={'geoid':str})
county["geoid"]=county.geoid.str.zfill(5)
national=pd.read_csv(data/'Figure3_national.csv').set_index('year')
fields=dict(zip(range(1960,2021,10),['60','70','80','90','00','0711','1721']))
assert not county.duplicated(['geoid','year']).any()
def calculate(edition,supplement=False):
    flags=pd.read_csv(data/f'ERS_{edition}_county_flags.csv',dtype={'fips':str}).set_index('fips')
    assert flags.index.is_unique
    if supplement:
        old=pd.read_csv(data/'ERS_2022_county_flags.csv',dtype={'fips':str}).set_index('fips')
        old=old[old.index.str.startswith('09')].copy()
        ct=pd.read_csv(data/'Connecticut_B17001.csv',dtype={'fips':str}).set_index('fips')
        assert len(old)==8 and set(old.index)==set(ct.index) and not set(old.index)&set(flags.index)
        old['hipov1721c']=ct.hipov1721c
        flags=pd.concat([flags,old])
    rows=[]; audit=[]; labels=[]
    for year, period in fields.items():
        field='hipov'+period+'c'
        if field not in flags: continue
        df=county.loc[county.year==year].copy()
        good=df.loc[df.population.gt(0)&np.isfinite(df.pm25)]
        check=national.loc[year]
        assert len(good)==check.counties_used and np.isclose(good.population.sum(),check.population_used,atol=1e-5,rtol=0)
        assert np.isclose(np.average(good.pm25,weights=good.population),check.pwe_ug_m3,rtol=0,atol=1e-11)
        label=good.geoid.map(flags[field])
        classified=good.loc[label.isin([0,1])].copy()
        classified['high']=label.loc[classified.index].astype(int)
        row={'year':year,'eligible_counties':len(good),'unmatched_id':sum(label.isna()),'unclassified':sum(label.eq(-1))}
        for high,group in [(0,'other'),(1,'high')]:
            subset=classified.loc[classified.high==high]
            row[group+'_pwe']=np.average(subset.pm25,weights=subset.population)
            row[group+'_population']=subset.population.sum()
            row[group+'_counties']=len(subset)
        row['difference']=row['high_pwe']-row['other_pwe']
        row['population_coverage']=classified.population.sum()/good.population.sum()
        assert row['high_counties']+row['other_counties']+row['unmatched_id']+row['unclassified']==len(good)
        assert np.isclose(np.average(classified.pm25,weights=classified.population),
                           np.average([row['high_pwe'],row['other_pwe']],weights=[row['high_population'],row['other_population']]))
        if supplement:
            assert not label.isna().any()
            labels.append(good[['year','geoid']].assign(high=label.astype(int)))
            un=good.loc[label.eq(-1)].copy()
            audit.append(un.assign(reason='ERS flag -1'))
            # Sharp bounds for the observed modeled county means, varying only unknown flags.
            assert len(un)<=16
            mat=((np.arange(1<<len(un))[:,None]>>np.arange(len(un)))&1)
            p=un.population.to_numpy()
            m=p*un.pm25.to_numpy()
            def avg(gr,A):
                n=row[gr+'_population']
                return (row[gr+'_pwe']*n+A@m)/(n+A@p)
            dif=avg('high',mat)-avg('other',1-mat)
            row['lower']=dif.min()
            row['upper']=dif.max()
            row['n_assignments']=len(dif)
        rows.append(row)
    if supplement:
        pd.concat(labels).to_csv(root/'Figure_S7_classified_panel.csv',index=False)
        pd.concat(audit).to_csv(root/'Figure_S7_unclassified.csv',index=False)
    return pd.DataFrame(rows)
calculate(2025).to_csv(root/'Figure_S7_2025_only.csv',index=False)
primary=calculate(2025,True)
primary.to_csv(root/'Figure_S7_values.csv',index=False)
calculate(2022).to_csv(root/'Figure_S7_2022_edition_sensitivity.csv',index=False)
primary.to_csv(root.parent/'si-figures/data/Figure_S7_values.csv',index=False)
