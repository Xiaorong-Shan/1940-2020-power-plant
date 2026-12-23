"""Check the old and current CAMPD methods against independent archived CSVs.

Run from the SI package after draw_si.py. Expects reference/ as detailed
in README.md. Neither the prior nor the updated summary is fitted to a target.
"""
import numpy as np
import pandas as pd
from campd_s6 import BASE, ATTR, KEY, classify, sample, summarize, totals, table_values

REF=BASE/'reference'
OUT=BASE/'output'
audit=[]


def comparison(label,results,ref):
    assert len(results)==len(ref)>0
    columns={'n':'n_facility_years' if 'n_facility_years' in ref else
             'n_records' if 'n_records' in ref else 'n_facilities',
             'mwh':'total_generation_mwh','mmbtu':'total_heat_input_mmbtu',
             'so2_tons':'total_so2_tons','nox_tons':'total_nox_tons',
             'ef':'aggregate_so2_g_kwh','nox_ef':'aggregate_nox_g_kwh',
             'rate':'aggregate_so2_lb_mmbtu'}
    for name,original in columns.items():
        if original not in ref:
            continue
        x=results[name].to_numpy()
        y=ref[original].to_numpy()
        tol=0 if name=='n' else (.0001 if name in ['mwh','mmbtu','so2_tons','nox_tons'] else 1e-10)
        np.testing.assert_allclose(x,y,rtol=0,atol=tol)
        audit.append(dict(series=label,metric=name,count=len(x),max_abs_error=abs(x-y).max(),tolerance=tol))


def reference(file):
    ref=pd.read_csv(REF/(file+'.csv'))
    if 'period' in ref:
        ref['period']=ref.period.str.replace('-','–',regex=False).str.replace('1995','1997',regex=False)
    return ref


def check():
    units=pd.read_csv(BASE/'data'/ATTR,low_memory=False)
    # The first row changes when unit order changes. All-unit flags must not.
    cols=['coal','control','all_control','n_units','reporting_units']
    def flags(u):return classify(u).set_index(KEY)[cols].sort_index()
    pd.testing.assert_frame_equal(flags(units),flags(units.iloc[::-1]))
    z,_=sample(BASE/'data')
    for legacy in [True,False]:
        method='legacy' if legacy else 'current'
        tbl,group,annual=summarize(z,legacy)
        stem='S6_legacy_first_row' if legacy else 'Table_S6'
        assert table_values(tbl)==table_values(pd.read_csv(OUT/(stem+'.csv')))
        for period,stats in [('annual',annual),('period',group)]:
            year='year' if period=='annual' else 'period'
            national=reference('coal_'+period+'_emission_factors'+('' if legacy else '_corrected'))
            if legacy:
                control=reference('coal_control_status_'+('annual' if period=='annual' else 'by_period'))
            else:
                control=reference('coal_control_binary_'+('annual' if period=='annual' else 'by_period')+'_corrected')
            for k in (['national','with'] if legacy else ['national','with','without']):
                selected=stats.loc[stats.group.eq(k)].sort_values(year)
                r=national if k=='national' else control
                if not legacy and k!='national':
                    r=r[r.binary_control_group.str.startswith('At least' if k=='with' else 'No unit')]
                r=r.sort_values(year)
                assert selected[year].tolist()==r[year].tolist()
                comparison('_'.join([method,period,k]),selected,r)
    for kind,name in [('annual','year'),('by_period','period')]:
        ref=reference('coal_control_status_detailed_'+kind+'_corrected')
        stats=[]
        for _,r in ref.iterrows():
            if name=='year':
                t=z[z.Year==r.year]
            else:
                start,end=map(int,r.period.split('–'))
                t=z[z.Year.between(start,end)]
            sel={'All units reported control':t.all_control,
                 'Mixed control status':t.control & ~t.all_control,
                 'No reported control':~t.control}[r.facility_control_group]
            stats.append(totals(t[sel]))
        comparison('three_groups_'+kind,pd.DataFrame(stats),ref)
    report=pd.DataFrame(audit)
    report.to_csv(OUT/'S6_reference_tests.csv',index=False)
    print('Validated',report['count'].sum(),'values across',len(report),'checks. Unit reordering leaves the revised flags unchanged.')


if __name__=='__main__':
    check()
