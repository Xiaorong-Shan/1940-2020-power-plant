"""Reproduce the CAMPD sample and S6 summaries from two input tables.

The attributes file must preserve the original EPA row order to reproduce
the retired first-row method. The current method is invariant to row order.
One emissions record is used per facility and year. Raw data are never
multiplied by the number of units.
"""
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
KEY = ['Facility ID', 'Year']
PERIODS = [(1997,1999),(2000,2004),(2005,2009),(2010,2014),(2015,2020)]
ATTR = 'facility-attributes-1995-2020-CAMPD.csv'
MASS = 'annual-emissions-facility-aggregation-1995-2020-CAMPD.csv'


def classify(units):
    # Flags are independent. Mixed-control facilities contribute their whole
    # facility mass and activity to the "at least one" group.
    f = units[KEY].copy()
    f['coal'] = units['Primary Fuel Type'].str.contains('Coal',case=False,na=False)
    f['reported'] = units['SO2 Controls'].fillna('').str.strip().ne('')
    return f.groupby(KEY,sort=False).agg(
        coal=('coal','any'), control=('reported','any'), all_control=('reported','all'),
        first_coal=('coal','first'), first_control=('reported','first'),
        n_units=('reported','size'), reporting_units=('reported','sum')).reset_index()


def sample(data):
    f = pd.read_csv(data/ATTR,usecols=KEY+['Primary Fuel Type','SO2 Controls'],low_memory=False)
    m = pd.read_csv(data/MASS).rename(columns={
        'SO2 Mass (short tons)':'so2','NOx Mass (short tons)':'nox',
        'Gross Load (MWh)':'gen','Heat Input (mmBtu)':'heat'})
    assert not m.duplicated(KEY).any()
    flags = classify(f)
    a = m[KEY+['gen','heat','so2','nox']].merge(flags,on=KEY,how='left',validate='1:1')
    assert len(a)==len(m)
    a = a.loc[a.Year.between(1997,2020) & a.coal.eq(True) & a.gen.gt(0)
              & a.heat.gt(0) & a.so2.ge(0) & a.nox.ge(0)].copy()
    # Reproduction screen inferred from the archived data. This pair of upper
    # limits recovers both exports, including annual mass and gross generation.
    # The exact original screening code was unavailable.
    a['so2_ef'] = a.so2*907.18474/a.gen
    a['nox_ef'] = a.nox*907.18474/a.gen
    keep = a.so2_ef.le(50) & a.nox_ef.le(20)
    assert len(a)==8591 and (~keep).sum()==39
    return a.loc[keep].copy(),a.loc[~keep].copy()


def totals(g):
    return dict(n=len(g),mwh=g.gen.sum(),mmbtu=g.heat.sum(),so2_tons=g.so2.sum(),
                nox_tons=g.nox.sum(),ef=g.so2.sum()*907.18474/g.gen.sum(),
                rate=g.so2.sum()*2000/g.heat.sum(),nox_ef=g.nox.sum()*907.18474/g.gen.sum())


def summarize(a,legacy=False):
    t=a.loc[a.first_coal].copy() if legacy else a.copy()
    if legacy:
        t['control']=t.first_control
    rows=[]
    detail=[]
    for start,end in PERIODS:
        g=t[t.Year.between(start,end)]
        v=totals(g)
        yes=totals(g[g.control])
        no=totals(g[~g.control])
        for k in ['n','mwh','mmbtu','so2_tons','nox_tons']:
            assert np.isclose(v[k],yes[k]+no[k])
        period=f'{start}–{end}'
        rows.append(dict(period=period,national_g_kWh=v['ef'],national_lb_MMBtu=v['rate'],
                         any_report_g_kWh=yes['ef'],no_report_g_kWh=no['ef'],
                         difference_pct=100*(yes['ef']/no['ef']-1)))
        for label,stats in [('national',v),('with',yes),('without',no)]:
            detail.append(dict(period=period,group=label,**stats))
    annual=[]
    for year,g in t.groupby('Year'):
        for group,sub in [('national',g),('with',g[g.control]),('without',g[~g.control])]:
            annual.append(dict(year=year,group=group,**totals(sub)))
    return pd.DataFrame(rows),pd.DataFrame(detail),pd.DataFrame(annual)


def table_values(t):
    return [[r[0]]+[f'{v:.2f}' for v in r[1:5]]+[f'{r[5]:.1f}'] for r in t.itertuples(index=False,name=None)]


def run(data=BASE/'data',out=BASE/'output'):
    out.mkdir(exist_ok=True)
    a,rejected=sample(data)
    current,detail,ann=summarize(a)
    prior,old_detail,old_ann=summarize(a,True)
    assert len(a)==8552 and a.first_coal.sum()==7744
    assert (a.first_coal & a.control & ~a.first_control).sum()==566
    assert ((~a.first_coal) & a.control).sum()==275
    assert a.control.sum()==4026
    assert len(ann)==72 and len(current)==5
    assert np.allclose(ann.query("group=='national'").ef,
                       ann.query("group=='national'").so2_tons*907.18474/
                       ann.query("group=='national'").mwh)
    groups=[]
    for start,end in PERIODS:
        g=a.loc[a.Year.between(start,end)]
        groups.append(dict(period=f'{start}–{end}',old_n=g.first_coal.sum(),new_n=len(g),
             added=(~g.first_coal).sum(),added_with_control=(~g.first_coal & g.control).sum(),
             reclassified=(g.first_coal & g.control & ~g.first_control).sum(),
             mixed=(g.control & ~g.all_control).sum(),with_control=g.control.sum(),
             no_control=(~g.control).sum()))
    for name,t in [('Table_S6',current),('Table_S6_groups',detail),('S6_annual_totals',ann),
                   ('S6_legacy_first_row',prior),('S6_legacy_groups',old_detail),
                   ('S6_legacy_annual',old_ann),('S6_record_changes',pd.DataFrame(groups)),
                   ('S6_screened_out',rejected),('S6_facility_years',a)]:
        t.to_csv(out/(name+'.csv'),index=False)
    print('S6 sample, first-row and all-unit counts',a.first_coal.sum(),len(a))
    return a,ann


if __name__=='__main__':
    run()
