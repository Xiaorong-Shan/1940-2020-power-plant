"""Harmonize all source county-years to the 2020 contiguous US county geography.

Inputs: nominal NHGIS A00AA series, Eckert et al. crosswalk ending in 2010,
2010 PL population-weighted Census block bridge, county means and state keys.
No rounding until display. Record every link and enforce state population totals.
"""
from pathlib import Path
import pandas as pd
import numpy as np
import argparse

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for opt in ('nhgis','eglp','bridge','project','out'):
        parser.add_argument('--'+opt,required=True,type=Path)
    a=parser.parse_args()
    out=a.out;out.mkdir(exist_ok=True,parents=True)
    years=list(range(1940,2021,10))
    n=pd.read_csv(a.nhgis,encoding='latin1')
    # Include non-FIPS county equivalents via GISJOIN. Exclude AK, HI and territories.
    n=n[n.GISJOIN.str[1:3].astype(int).between(1,56)&~n.GISJOIN.str[1:3].isin(['02','15'])].copy()
    n['code']=(n.STATEFP*1000+n.COUNTYFP).astype('Int64')
    n=n.melt(id_vars=['GISJOIN','STATE','COUNTY','code'],value_vars=[f'A00AA{y}'for y in years],var_name='series',value_name='people')
    n['year']=n.series.str[-4:].astype(int)
    n=n[n.people.gt(0)].copy()
    n['st']=n.GISJOIN.str[1:3].astype(int)
    assert set(n.year)==set(years) and n.st.nunique()==49 and not n.duplicated(['year','GISJOIN']).any()
    w=pd.read_csv(a.eglp,low_memory=False,usecols=['Year','GISJOIN','GISJOIN_2010','FIPS_2010','weight_population','weight'])
    w.columns=[{'Year':'year','FIPS_2010':'source','weight':'area','weight_population':'popwt'}.get(c,c)for c in w.columns]
    w=w[w.year.isin(years)&(w.popwt.gt(0)|w.area.gt(0))].copy()
    b=pd.read_csv(a.bridge)
    assert b.source.nunique()==3109 and b.target.nunique()==3108
    assert not b.duplicated(['source','target']).any() and (b.source//1000==b.target//1000).all()
    np.testing.assert_allclose(b.groupby('source').fraction.sum(),1,rtol=0,atol=1e-10)
    n10=n[n.year==2010].set_index('code').people
    np.testing.assert_array_equal(b.population2010,b.source.map(n10))
    h=n[n.year<2010].merge(w,on=['year','GISJOIN'],how='left',validate='1:m')
    assert not h[['source','popwt','area']].isna().any().any()
    assert (h.st==h.source//1000).all()
    for field in ('popwt','area'):
        totals=h.groupby(['GISJOIN','year'])[field].transform('sum')
        np.testing.assert_allclose(totals,1,atol=1e-6)
        h[field]/=totals
    t=n[n.year==2010].copy()
    t['source']=t.code;t['area']=t['popwt']=1.
    h=pd.concat([h,t],ignore_index=True).merge(b[['source','target','fraction']],on='source',how='left')
    assert h.target.notna().all()
    g=n[n.year==2020].copy();g['target']=g.code
    g['area']=g['popwt']=g['fraction']=1.
    cross=pd.concat([h,g],ignore_index=True)
    cross['target']=cross.target.astype(int)
    cross['weight']=cross.popwt*cross.fraction
    cross['weight_area']=cross.area*cross.fraction
    cross['assigned']=cross.people*cross.weight
    cross['area_assigned']=cross.people*cross.weight_area
    assert (cross.st==cross.target//1000).all()
    assert cross.source.isna().eq(cross.year.eq(2020)).all()
    cross.to_csv(out/'all_population_paths.csv',index=False)
    key=['year','GISJOIN','target']
    x=cross.groupby(key,as_index=False)[['weight','weight_area','assigned','area_assigned']].sum()
    x=x.merge(n,on=['year','GISJOIN'],validate='m:1')
    assert not x.weight.lt(0).any()
    np.testing.assert_allclose(x.groupby(['year','GISJOIN']).weight.sum(),1,rtol=0,atol=1e-10)
    x['destinations']=(x.weight>0).groupby([x.year,x.GISJOIN]).transform('sum')
    x['off_code']=x.code.ne(x.target).fillna(True)
    x.to_csv(out/'county_crosswalk.csv',index=False)
    state=n.groupby(['year','st']).people.sum().to_frame().join(x.groupby(['year','st'])[['assigned','area_assigned']].sum())
    assert len(state)==441
    for j in ('assigned','area_assigned'):
        np.testing.assert_allclose(state.people,state[j],rtol=0,atol=1e-5)
    state.to_csv(out/'state_mass_balance.csv')
    f=a.project/'main-figures/data'
    orig=pd.read_csv(f/'county_pm25_pop_1940_2020.csv')
    d=orig[['year','geoid','pm25']].merge(pd.read_csv(f/'county_states.csv'),on='geoid',validate='m:1')
    direct=n.dropna(subset=['code']).rename(columns={'code':'geoid','people':'direct'})
    d=d.merge(direct[['year','geoid','direct']],on=['year','geoid'],how='left',validate='1:1')
    z=x.groupby(['year','target'])[['assigned','area_assigned']].sum().reset_index()
    d=d.merge(z.rename(columns={'target':'geoid','assigned':'population','area_assigned':'area'}),on=['year','geoid'],how='outer',validate='1:1')
    assert len(d)==27972 and d.pm25.notna().all()
    d[['population','area','direct']]=d[['population','area','direct']].fillna(0)
    assert d.population.min()>=0 and np.isfinite(d.population).all()
    d['rename']=d.direct.copy()
    for old,new in [(12025,12086),(46113,46102)]:
        s=n[n.code==old].set_index('year').people
        flag=(d.geoid==new)&d.year.isin(s.index)
        assert (d.loc[flag,'direct']==0).all()
        d.loc[flag,'rename']=d.loc[flag,'year'].map(s)
    dests=set(d.geoid)
    unmatched=x[~x.code.isin(dests)&(x.weight>0)].copy()
    unmatched.to_csv(out/'unmatched_county_resolution.csv',index=False)
    summary=[];strows=[]
    for yr,v in d.groupby('year'):
        q=x[(x.year==yr)&(x.weight>0)]
        p=v.population.sum()
        assert abs(p-n[n.year==yr].people.sum())<1e-5
        assert (v.direct==v.population).all() if yr==2020 else True
        count=q.GISJOIN.nunique()
        row={'year':yr,'sources':count,'split_sources':q[q.destinations>1].GISJOIN.nunique(),
             'targets':int((v.population>0).sum()),'off_code_population':q.loc[q.off_code,'assigned'].sum(),
             'share_reallocated_pct':100*q.loc[q.off_code,'assigned'].sum()/p,
             'direct_missing':round(p-v.direct.sum()),'population_total':round(p)}
        for k in ('direct','rename','population','area'):
            row[k+'_pwe']=np.average(v.pm25,weights=v[k])
        summary.append(row)
        for state,gp in v.groupby('state_abbr'):
            strows.append([state,yr]+[np.average(gp.pm25,weights=gp[k])for k in ('direct','rename','population','area')])
    diag=pd.DataFrame(summary)
    print(diag.round(6).to_string(index=False))
    diag.to_csv(out/'geography_sensitivity.csv',index=False)
    pd.DataFrame(strows,columns=['state_abbr','year','direct','rename','population','area']).to_csv(out/'state_sensitivity.csv',index=False)
    d.to_csv(out/'county_weights_comparison.csv',index=False)
    result=d[['geoid','year','pm25','population']]
    national=diag[['year','targets','population_total','population_pwe']].copy()
    national.columns=['year','counties_used','population_used','pwe_ug_m3']
    national.insert(1,'counties_total',3108)
    for folder in ('main-figures','si-figures'):
        result.to_csv(a.project/folder/'data/county_pm25_pop_1940_2020.csv',index=False)
    national.to_csv(f/'national_pwe_by_year.csv',index=False)
    result.to_csv(a.project/'figure-s7/data/Figure3_counties.csv',index=False)
    national.to_csv(a.project/'figure-s7/data/Figure3_national.csv',index=False)
if __name__=='__main__':main()
