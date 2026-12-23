"""Check calibration transfer, monitor rankings, and the high-input tail."""
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd
root,inputs,fit,out=map(Path,sys.argv[1:5])
main=root/'main-figures/data'
with ZipFile(inputs/'HyADS_GAM_R.zip')as z:
    val=pd.read_csv(z.open('outputs/validation_pairs_net_plus_baseline.csv'),dtype={'run':str})
    val=val[val.run.eq('2005')&val.year.eq(2006)]
    assert len(val)==6371
    test=pd.read_csv(fit/'census_fit_2006.csv').set_index('cell')
    np.testing.assert_allclose(test.loc[val.cell,'cmaq.ddm'],val.ref)
with ZipFile(inputs/'HyADS_Figure5_100km_Reproducibility.zip') as z:
    w=pd.read_csv(z.open('inputs/county_weights.csv.gz'),compression='gzip')
    grid=pd.read_csv(z.open('inputs/grid.csv'))
    tar=pd.read_csv(z.open('inputs/grid_targets.csv.gz'),compression='gzip')
rows=[]
for model in ['Lucas','MM','GAM']:
    err=val[model]+val.baseline-val.ref
    row=[model,np.sqrt(np.mean(err**2)),np.sqrt(np.mean(err[val.high]**2)),sum(val.high)]
    for yr in [1980,1990]:
        t=tar[tar.year==yr].merge(grid,on='cell')
        v=pd.read_csv(main/f'Figure4_matched_monitor_data_{yr}.csv').query('included')
        join=v.merge(t[['x','y',model]].rename(columns={model:'check'}),left_on=['hyads_x','hyads_y'],right_on=['x','y'],validate='m:1')
        key='modeled' if model=='Lucas' else model
        assert len(join)==len(v)
        np.testing.assert_allclose(join[key],join.check,rtol=0,atol=2e-8)
        row+=[len(v),v.observed.corr(v[key]),v.observed.corr(v[key],method='spearman')]
    rows.append(row)
q=pd.DataFrame(rows,columns='model RMSE2006 RMSE2006_high n_high n1980 Pearson1980 Spearman1980 n1990 Pearson1990 Spearman1990'.split())
print(q.round(4).to_string(index=False))
q.to_csv(out/'transfer.csv',index=False)
d=pd.read_csv(main/'county_pm25_pop_1940_2020.csv')
train=pd.read_csv(fit/'census_fit_2005.csv')
maxH=train.hyads.max()/1e9
rows=[]
for yr,t in tar.groupby('year'):
    pop=d[d.year==yr].set_index('geoid').population
    pw=(w.geoid.map(pop)*w.weight/pop.sum()).groupby(w.cell).sum().reindex(grid.cell,fill_value=0).values
    h=t.set_index('cell').loc[grid.cell,'hyads'].values/1e9
    v=-grid.b/(2*grid.c)
    def curve(x):return np.exp(grid.alpha)*np.expm1(grid.b*x+grid.c*x*x)
    hi=h>maxH
    rows.append([yr,maxH,h.max(),hi.sum(),100*pw[hi].sum(),curve(h)@pw,curve(np.minimum(h,v))@pw,curve(np.minimum(h,maxH))@pw])
u=pd.DataFrame(rows,columns='year train_max_H max_H cells_above_training weight_above_training_pct quadratic vertex_cap input_cap'.split())
print(u.round(4).to_string(index=False))
u.to_csv(out/'high_tail.csv',index=False)
