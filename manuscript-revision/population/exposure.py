"""Rebuild all population-dependent analyses from transport counts and grid targets."""
import pandas as pd
import numpy as np
from pathlib import Path
import argparse, gzip
from zipfile import ZipFile

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['project','out','archive','calibrations']:
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    z=ZipFile(a.archive)
    def read(n):
        return pd.read_csv(z.open('inputs/'+n),compression='gzip' if n.endswith('gz')else None)
    out=a.out
    m=a.project/'main-figures/data'
    s=a.project/'si-figures/data'
    models=['Lucas','MM','GAM']
    grid=read('grid.csv')
    w=read('county_weights.csv.gz')
    tar=read('grid_targets.csv.gz')
    obs=read('records.csv')
    bg=read('buffer_grid.csv.gz')
    bc=read('buffer_county.csv.gz')
    K=read('curve_constants.csv').set_index('index').at['K','value']
    b,c,base=grid.b.values,grid.c.values,np.exp(grid.alpha.values)
    vertex=-b/(2*c)
    def f(x):
        return base*np.expm1(b*x+c*x*x)
    d=pd.read_csv(out/'county_weights_comparison.csv')
    def pop(yr,method='population'):
        return d.loc[d.year.eq(yr)].set_index('geoid')[method].fillna(0)
    def weights(yr,method='population'):
        u=pop(yr,method)
        return (w.weight*w.geoid.map(u)/u.sum()).groupby(w.cell).sum().reindex(grid.cell,fill_value=0).values
    def gridyear(t,yr):
        return t.loc[t.year==yr].set_index('cell').loc[grid.cell]
    def counts(o,yr):
        v=np.frombuffer(gzip.decompress(z.read(f'inputs/counts_{yr}.bin.gz')),dtype='<i4').reshape(len(o),len(grid))
        assert (v>=0).all()
        return v*(o.tons.values[:,None]/12e9)
    # Alternative training comparisons retain the fixed 1999 transport experiments for both years.
    fits=pd.read_csv(a.calibrations/'archive.csv',dtype={'trained':str})
    tests=[]
    for mo in models:
        for train in ['2005','2006','pooled']:
            fit=pd.read_csv(a.calibrations/f'calibrated_{train}.csv')
            vals=[]
            for yr in [1990,2000]:
                val=gridyear(fit,yr)[mo].values
                prev=fits[(fits.year==yr)&(fits.model==mo)&(fits.trained==train)].pwe.item()
                np.testing.assert_allclose(val@weights(yr,'direct'),prev,rtol=0,atol=1e-8)
                vals.append(val@weights(yr))
            tests.append([mo,train,*vals,100*(vals[0]/vals[1]-1)])
    training=pd.DataFrame(tests,columns=['model','training','pwe1990','pwe2000','pct_change'])
    training.to_csv(out/'training.csv',index=False)
    pieces=[]; panels=[]
    for yr,o in obs.groupby('year'):
        h=counts(o,yr)
        H=h.sum(axis=0)
        t=gridyear(tar,yr)
        np.testing.assert_allclose(H,t.hyads/1e9,rtol=0,atol=1e-9)
        np.testing.assert_allclose(f(H),t.Lucas,rtol=0,atol=1e-9)
        pw=weights(yr)
        u=pop(yr)
        ss,idx=np.unique(o.site,return_inverse=True)
        agg=np.zeros((len(ss),len(grid)))
        np.add.at(agg,idx,h)
        bw=bg[bg.site.isin(ss)].copy()
        col=bw.cell.map(grid.reset_index().set_index('cell')['index']).to_numpy()
        row=bw.site.map(pd.Series(np.arange(len(ss)),index=ss)).to_numpy()
        bw['p']=bw.frac*bw.geoid.map(u)
        den=bw.groupby('site').p.sum()
        bx=bc[bc.site.isin(ss)].copy()
        full=(bx.frac*bx.geoid.map(u)).groupby(bx.site).sum()
        v=o.groupby('site').tons.sum().to_frame().reindex(ss)
        v['year']=yr
        v['coverage']=den/full
        assert v.coverage.between(0,1+1e-8).all()
        v['eligible']=v.coverage>=.99-1e-8
        for mo in models:
            val=t[mo].values
            conc=(w.cell.map(t[mo]).fillna(0)*w.weight).groupby(w.geoid).sum().reindex(u.index)
            if mo=='Lucas':
                np.testing.assert_allclose(conc,d[d.year==yr].set_index('geoid').pm25.reindex(u.index),rtol=0,atol=1e-8)
            scale=np.divide(val,H,out=np.zeros_like(H),where=H>0)
            v['national_'+mo]=agg@(pw*scale)
            num=(bw.p*agg[row,col]*scale[col]).groupby(bw.site).sum()
            v['local_'+mo]=(num/den).where(v.eligible)
            np.testing.assert_allclose(v['national_'+mo].sum(),val@pw,rtol=0,atol=1e-9)
            panels.append([yr,mo,*[np.average(conc,weights=pop(y).reindex(u.index)) for y in [yr,1970,1980]]])
        pieces.append(v.reset_index())
    site=pd.concat(pieces,ignore_index=True)
    site.to_csv(out/'site_year.csv',index=False)
    panel=pd.DataFrame(panels,columns=['year','model','contemporary','fixed1970','fixed1980'])
    panel.to_csv(out/'calibrations.csv',index=False)
    local=site[site.eligible]
    common=set(local.groupby('site').size().loc[lambda q:q==6].index)
    ends=set(local[local.year==1940].site)&set(local[local.year==1990].site)
    rows=[]
    for yr,x in local.groupby('year'):
        e=x.local_Lucas
        rows.append([yr,len(x),sum(site.year==yr)-len(x),e.mean(),e.median(),e.quantile(.25),e.quantile(.75),
            x.local_MM.mean(),x.local_GAM.mean(),len(common),e[x.site.isin(common)].mean(),
            len(ends) if yr in [1940,1990] else np.nan,e[x.site.isin(ends)].mean() if yr in [1940,1990] else np.nan])
    loc=pd.DataFrame(rows,columns='year eligible excluded mean median p25 p75 mean_MM mean_GAM in_all_six mean_same_sites n_endpoint_panel mean_endpoint_panel'.split())
    loc.to_csv(s/'local_100km.csv',index=False)
    by=site.groupby('site')[['tons']+['national_'+k for k in models]].sum()
    assert len(by)==852
    rank=by.tons.sort_values(ascending=False)
    rows=[]
    for mo in models:
        exp=by['national_'+mo].sort_values(ascending=False)/6
        if mo=='Lucas':
            r=pd.read_csv(z.open('results/ranked_sites_Lucas.csv')).set_index('site').loc[exp.index]
            np.testing.assert_allclose(r.sum_tons,by.tons.reindex(r.index),rtol=1e-10)
            r['mean_national_ug_m3']=exp
            r['rank_pwe']=np.arange(1,len(r)+1)
            r['rank_so2']=rank.rank(method='first',ascending=False)
            r['share_pct']=exp/exp.sum()*100
            r['cumulative_pct']=r.share_pct.cumsum()
            r.to_csv(m/'ranked_sites_Lucas.csv')
            top=exp.head(9).index
        for cut in [1,5,10,20,30]:
            n=int(np.ceil(len(exp)*cut/100))
            l=exp.head(n);q=exp.loc[rank.head(n).index]
            v1=l.sum()*100/exp.sum();v2=q.sum()*100/exp.sum()
            rows.append([mo,cut,n,len(by),len(l.index.intersection(q.index)),v1,v2,v1-v2])
    comparison=pd.DataFrame(rows,columns='model cutoff_pct n sites overlap pwe_rank_share emissions_rank_share difference_pp'.split())
    comparison.to_csv(m/'rank_comparison.csv',index=False)
    rows=[]
    for yr,o in obs.groupby('year'):
        pw=weights(yr)
        h=counts(o,yr)
        H=h.sum(0)
        H0=np.maximum(0,H-h[o.site.isin(top)].sum(axis=0))
        t=gridyear(tar,yr)
        A=np.log1p(t.MM.values/base)*(K+H)/np.where(H>0,H,1)
        delta=(f(H)-f(H0))*pw
        over=H>vertex
        rows.append([yr,over.sum(),100*pw[over].sum(),(delta<-1e-15).sum(),delta.sum(),delta[~over].sum(),
            delta[over].sum(),(f(np.minimum(vertex,H))-f(np.minimum(vertex,H0)))@pw,
            (t.MM.values-base*np.expm1(A*H0/(K+H0)))@pw])
    dele=pd.DataFrame(rows,columns='year above weight_pct increase quadratic pre post capped MM'.split())
    dele.to_csv(out/'deletion.csv',index=False)
    names=read('counties.csv.gz')[['geoid','state_name','county_name']].drop_duplicates()
    x=d[['geoid','year','pm25','population','state_abbr']].merge(names,validate='m:1',how='left')
    assert len(x)==3108*9 and x.notna().all().all()
    x['national_contribution_ug_m3']=x.pm25*x.population/x.groupby('year').population.transform('sum')
    x['share_pct']=100*x.national_contribution_ug_m3/x.groupby('year').national_contribution_ug_m3.transform('sum')
    x.sort_values(['year','share_pct'],ascending=[True,False]).to_csv(s/'county_contributions.csv',index=False)
    state=x.groupby(['year','state_abbr'],as_index=False)[['share_pct','national_contribution_ug_m3']].sum()
    state['rank']=state.groupby('year').share_pct.rank(ascending=False)
    state.to_csv(s/'state_contributions.csv',index=False)
    for fbase in ['calibrations','deletion','geography_sensitivity','state_sensitivity','training']:
        (s/(fbase+'.csv')).write_bytes((out/(fbase+'.csv')).read_bytes())
    print('National grid, county and site totals agree. Minimum local coverage:',site.coverage.min())
    for q in [training,loc,comparison.query('model=="Lucas" or cutoff_pct==10'),dele]:
        print(q.round(6).to_string(index=False))
if __name__=='__main__':
    main()
