"""Validate Data S1 and optionally regenerate all figures in an isolated directory."""
from pathlib import Path
import sys, argparse, gzip, subprocess, shutil
import pandas as pd, numpy as np
root=Path(__file__).resolve().parent
data=root/'results'
sys.path.insert(0,str(root/'table-s12'))
from calibration_comparison import compute
def read(name):
    f=data/(name+'.csv')
    if not f.is_file():f=f.with_suffix('.csv.gz')
    return pd.read_csv(f,float_precision='round_trip')
def equal(a,b):
    np.testing.assert_allclose(a,b,atol=1e-8,rtol=1e-10)
def check():
    d=read('county_panel')
    assert len(d)==9*3108 and (d.weight>0).all() and not d.duplicated(['year','geoid']).any()
    equal(d.groupby('year').weight.sum(),1)
    d=d.merge(read('county_states'),on='geoid',validate='m:1')
    d['national_contribution_ug_m3']=d.pm25*d.weight
    q=d.groupby('year').national_contribution_ug_m3.sum()
    n=read('national_pwe_by_year').set_index('year')
    equal(q,n.loc[q.index].pwe_ug_m3)
    d['share_pct']=d.national_contribution_ug_m3/d.year.map(q)*100
    mass=read('state_mass_balance')
    assert len(mass)==441
    assert (mass.people-mass.assigned).abs().max()<1e-5
    equal(mass.groupby('year').people.sum(),n.population_used)
    keys=['state_abbr','year']
    state=d.groupby(keys)[['national_contribution_ug_m3','weight','share_pct']].sum()
    state['exposure']=state.national_contribution_ug_m3/state.weight
    equal(state.exposure,read('state_sensitivity').set_index(keys).sort_index().population)
    equal(state.share_pct,read('state_contributions').set_index(keys).sort_index().share_pct)
    peak=read('State_peak_comparison').set_index('state_abbr').sort_index()
    equal(state.exposure.unstack().idxmax(axis=1),peak.highest_year)
    un=read('unmatched_links')
    u=un.groupby(['year','GISJOIN']).weight.sum()
    assert len(u)==66 and un.GISJOIN.nunique()==17
    equal(u,1)
    sy=read('site_year')
    co=read('rank_comparison')
    local=read('local_100km')
    assert sy.site.nunique()==852 and len(sy)==sy.eligible.sum()
    equal(sy.groupby('year').local_Lucas.mean(),local['mean'])
    common=sy[sy.groupby('site').year.transform('size')==6]
    assert common.site.nunique()==36
    equal(common.groupby('year').local_Lucas.mean(),local.mean_same_sites)
    for model in ['Lucas','MM','GAM']:
        key='national_'+model
        totals=sy.groupby('year')[key].sum()
        if model=='Lucas':equal(totals,q.loc[totals.index])
        equal(totals,read('calibrations').query('model==@model').sort_values('year').contemporary)
        units=sy.groupby('site')[[key,'tons']].sum()
        for r in co[co.model==model].itertuples():
            hi=units.nlargest(r.n,key)
            bymass=units.nlargest(r.n,'tons')
            assert len(hi.index.intersection(bymass.index))==r.overlap
            equal([r.pwe_rank_share,r.emissions_rank_share],100*np.array([hi[key].sum(),bymass[key].sum()])/units[key].sum())
    p=read('Figure_S7_values')
    equal(p.high_pwe-p.other_pwe,p.difference)
    assert (p.upper*p.lower>0).all()
    pc=d.merge(read('poverty_groups'),on=['geoid','year'],validate='1:1')
    assert len(pc)==3108*7
    for yr,g in pc.groupby('year'):
        pr=p.set_index('year').loc[yr]
        def avg(h):
            y=g[g.high==h]
            return np.average(y.pm25,weights=y.weight)
        equal([avg(0),avg(1),sum(g.high==-1),g[g.high>=0].weight.sum()],[pr.other_pwe,pr.high_pwe,pr.unclassified,pr.population_coverage])
        missing=g[g.high==-1]
        assert len(missing)<=16
        u=((np.arange(2**len(missing))[:,None]>>np.arange(len(missing)))&1)
        def fill(h,v):
            y=g[g.high==h]
            return (y.national_contribution_ug_m3.sum()+v@missing.national_contribution_ug_m3.values)/(y.weight.sum()+v@missing.weight.values)
        contrasts=fill(1,u)-fill(0,1-u)
        equal([min(contrasts),max(contrasts)],[pr.lower,pr.upper])
    a,b=compute(data)
    equal(b.PWE1980-b.PWE1970,b.change_contemporary)
    ef=read('S6_annual_totals').query('group=="national"')
    assert ef.n.sum()==8552
    periods=read('Table_S6')
    for r in periods.itertuples():
        lo,hi=map(int,r.period.split('–'))
        h=ef[ef.year.between(lo,hi)].sum(numeric_only=True)
        equal([h.so2_tons*907.18474/h.mwh,h.so2_tons*2000/h.mmbtu],[r.national_g_kWh,r.national_lb_MMBtu])
    print('Passed: 27,972 county-years, 441 state-years, 66 historical links by source-year, 852 sites, three calibrations, S6, S7 and S12.')
    return d
def draw(dest,d):
    dest.mkdir(parents=True,exist_ok=False)
    for f in ['main-figures','si-figures']:
        shutil.copytree(root/f/'source',dest/f/'source',ignore=shutil.ignore_patterns('__pycache__'))
    m=dest/'main-figures/data';s=dest/'si-figures/data'
    m.mkdir();s.mkdir()
    for f in [m,s]:
        for name in ('boundaries.csv.gz','state_boundaries_2020_albers.csv.gz','county_states.csv'):
            shutil.copyfile(data/name,f/name)
        # A common factor within year cancels for every rendered population-weighted mean.
        d[['geoid','year','pm25','weight']].rename(columns={'weight':'population'}).to_csv(f/'county_pm25_pop_1940_2020.csv',index=False)
    for name in ['Figure2a_national_short_tons','Figure2b_by_fuel_short_tons','national_pwe_by_year','Figure4_regional_statistics','Figure4_matched_monitor_data_1980','Figure4_matched_monitor_data_1990','rank_comparison','ranked_sites_Lucas','coal_inventory_vs_hyads','epa_utility_coal']:
        read(name).to_csv(m/(name+'.csv'),index=False)
    read('coal_by_sector').to_csv(m/'coal_records.csv',index=False)
    d.merge(read('county_names'),on='geoid',validate='m:1').to_csv(s/'county_contributions.csv',index=False)
    for name in ['state_contributions','geography_sensitivity','state_sensitivity','calibrations','training','Figure_S6_annual','Figure_S7_values','local_100km','Figure_S9_annual_million_short_tons']:
        shutil.copyfile(data/(name+'.csv'),s/(name+'.csv'))
    read('holdout_pairs').to_csv(s/'TableS4_holdout_predictions.csv',index=False)
    for path in [m.parent/'source/draw.py',s.parent/'source/draw_si.py']:
        subprocess.run([sys.executable,str(path)],check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--draw',type=Path,help='New folder for the rendered files')
    args=p.parse_args()
    frame=check()
    if args.draw:draw(args.draw,frame)
