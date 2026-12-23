"""Supporting figures for the power plant manuscript, using the main figure theme.

From si-figures, run python source/draw_si.py for S1–S9. Optional arguments
are figure numbers. For example, append 2 3 4 to render only those figures.
Figures S2–S4 are drawn from the population and calibration CSVs.
No model training, parameter estimation or changes to inventory values occur here.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from matplotlib import colors as col, colormaps
from reportlab.lib.colors import HexColor

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE.parent/'main-figures/source'))
import draw as d

d.BASE = BASE
d.TMP = BASE/'working'
d.OUT = BASE/'output'
for folder in (d.TMP,d.OUT):
    folder.mkdir(exist_ok=True)

YEARS = list(range(1940,2000,10))
XPERIOD = (1936,1994)
PM = 'Coal PM|_2.5| (µg m|^−3|)'
EF = 'SO|_2| emission factor (g kWh|^−1|)'
FUELS = [d.black,d.blue,d.orange,'#208075','#737373']
DASHES = [None,[11,4],[2,3,9,3],[1.5,3],[8,3,4,3]]


def series(X,Y,years,values,key):
    pts=[(X(t),Y(v)) for t,v in zip(years,values)]
    d.path(key,pts)
    for x,y in pts:
        d.mark(x,y,key)


def legend(y,items,gap=18):
    w=d.legend_key
    total=sum(w+4+d.width(s,d.small) for k,s in items)+(len(items)-1)*gap
    x=(d.W-total)/2
    for k,s in items:
        segment=[(x+w*.10,y),(x+w*.90,y)]
        if isinstance(k,int):
            d.rule(segment,FUELS[k],d.stroke,DASHES[k])
        elif k in ['egrid','nei']:
            if k=='egrid':
                d.circle(x+w/2,y,3.1,d.blue)
            else:
                triangle=[(x+w/2,y-3.95),(x+w/2-3.65,y+2.4),(x+w/2+3.65,y+2.4)]
                fillpath(triangle,d.orange)
        elif k=='equal':
            d.rule(segment,'#535353',1.14,[4.4,4.4])
        elif k.startswith('#'):
            d.box(x+6,y-4,w-12,8,k)
        else:
            d.path(k,segment)
            d.mark(x+w/2,y,k)
        d.lab(x+w+4,y+3.15,s,d.small,'left')
        x+=w+4+d.width(s,d.small)+gap


def fillpath(pts,color,alpha=1):
    p=d.c.beginPath()
    p.moveTo(pts[0][0],d.H-pts[0][1])
    for x,y in pts[1:]:
        p.lineTo(x,d.H-y)
    p.close()
    d.c.setFillColor(HexColor(color))
    d.c.setFillAlpha(alpha)
    d.c.drawPath(p,fill=1,stroke=0)


def maps(z,column,shares):
    cm=colormaps['Blues']
    missing='#B9BEC4'
    assert not z.duplicated(['year','geoid']).any()
    for i,year in enumerate(YEARS):
        cx=102.5+(i%3)*168
        top=16.4+(i//3)*111.2
        d.lab(cx,top-5.2,year)
        X,Y=d.mapcoords(cx,top,146.7)
        a=z[z.year==year].set_index('geoid')[column]
        assert len(a)==3108 and a.min()>=0
        if shares:
            assert a.notna().all() and np.isclose(a.sum(),100)
            scale=np.sqrt(a.clip(upper=.15)/.15)
        else:
            assert a.notna().all()
            scale=a.clip(upper=8)/8
        colors={g:missing if pd.isna(v) else col.to_hex(cm(v)) for g,v in scale.items()}
        d.polygons(X,Y,colors,True,None,.16)
        d.polygons(X,Y,None,False,'#5f6772',.24)
    if shares:
        d.lab(218,240.4,'Share of national PWE (%)',ha='right')
        ticks=[0,.01,.04,.09,.15]
        d.colorbar(231,234,203,8,cm,np.sqrt(np.array(ticks)/.15),['0','0.01','0.04','0.09','≥0.15'])
    else:
        d.lab(218,240.4,'County mean coal PM|_2.5| (µg m|^−3|)',ha='right')
        d.colorbar(231,234,212,8,cm,np.linspace(0,1,5),['0','2','4','6','≥8'])


def s1():
    d.start('Figure_S1',468)
    county=d.table('county_contributions.csv')
    states=d.table('state_contributions.csv')
    d.tag('a')
    maps(county,'share_pct',True)
    d.tag('b',0,267)
    for i,z in enumerate([county,states]):
        top=z[z.year==1990].nlargest(10,'share_pct')
        x,y,w,h=[(80,285,170,149),(319,285,189,149)][i]
        xmax=[3.6,9.3][i]
        d.lab(x+w/2,y-8,['Counties','States'][i])
        X,Y=d.axes(x,y,w,h,(0,xmax),(0,10),[range(4),range(0,10,2)][i],[],
                   'Share of national PWE (%)',None)
        for j,r in enumerate(top.itertuples()):
            label=(r.county_name+', ' if i==0 else '')+r.state_abbr
            d.lab(x-6,Y(9.5-j)+3.1,label,d.small,'right')
            d.box(x,Y(9.82-j),X(r.share_pct)-x,h*.064,d.blue)
        d.frame(x,y,w,h)
    d.finish()


def s5():
    d.start('Figure_S5',262)
    maps(d.table('county_pm25_pop_1940_2020.csv'),'pm25',False)
    d.finish()


def s2():
    v=d.table('geography_sensitivity.csv')
    d.start('Figure_S2',218)
    assert v.targets.eq(3108).all()
    for i,values in enumerate([v.direct_missing/1e6,1000*(v.population_pwe-v.direct_pwe)]):
        d.tag('ab'[i],270*i)
        x,y,w,h=47+270*i,16,211,162
        lim=[(0,2.1),(-19,2)][i]
        ticks=[[0,.5,1,1.5,2],[-15,-10,-5,0]][i]
        label=['Population omitted (millions)','Change in national PWE (ng m|^−3|)'][i]
        X,Y=d.axes(x,y,w,h,(1933,2027),lim,v.year[::2],ticks,'Year',label,
            yformat=lambda u:f'{u:g}'.replace('-','−'),offset=31,xgrid=False)
        for year,val in zip(v.year,values):
            d.box(X(year)-6,min(Y(0),Y(val)),12,abs(Y(val)-Y(0)),d.blue if i==0 else d.orange)
        if i: d.rule([(x,Y(0)),(x+w,Y(0))],d.black,.72)
        d.frame(x,y,w,h)
    d.finish()


def s3():
    v=d.table('state_sensitivity.csv')
    d.start('Figure_S3',238)
    for i,state in enumerate(['FL','VA']):
        a=v[v.state_abbr==state]
        d.tag('ab'[i],270*i)
        x,y,w,h=50+i*270,18,205,160
        lim=[(-.17,.02),(-.065,.015)][i]
        ticks=[[-.16,-.12,-.08,-.04,0],[-.06,-.04,-.02,0]][i]
        label=['Florida','Virginia'][i]+' PWE change (µg m|^−3|)'
        X,Y=d.axes(x,y,w,h,(1935,2025),lim,a.year.iloc[::2],ticks,'Year',label,
             yformat=lambda u:(f'{u:.2f}' if u else '0').replace('-','−'),offset=36)
        d.rule([(x,Y(0)),(x+w,Y(0))],'#808080',1.05,[4,3])
        series(X,Y,a.year,a.population-a.direct,'recon')
        if not i:series(X,Y,a.year,a.population-a['rename'],'epa')
    legend(224,[('recon','Relative to direct matching'),('epa','Relative to two code corrections (FL)')])
    d.finish()


def s4():
    v=d.table('calibrations.csv')
    t=d.table('training.csv')
    d.start('Figure_S4',238)
    for i in range(2):
        d.tag('ab'[i],270*i)
        x,y,w,h=49+i*270,18,206,160
        if i==0:
            X,Y=d.axes(x,y,w,h,XPERIOD,(0,3),YEARS,[0,1,2,3],'Year','National PWE (µg m|^−3|)',offset=26)
        else:
            X,Y=d.axes(x,y,w,h,(-.5,2.5),(-15,55),range(3),[-10,0,10,20,30,40,50],
                'Training data','1990 relative to 2000 (%)',xformat=lambda n:['2005','2006','Both'][n],
                yformat=lambda a:str(a).replace('-','−'),offset=30,xgrid=False)
            d.rule([(x,Y(0)),(x+w,Y(0))],'#808080',1.05,[4,3])
        for j,(mo,key) in enumerate(zip(['Lucas','MM','GAM'],['epa','recon','ap'])):
            if not i:
                a=v[v.model==mo]
                series(X,Y,a.year,a.contemporary,key)
            else:
                a=t[t.model==mo].set_index('training').loc[['2005','2006','pooled']]
                for u,val in enumerate(a['pct_change']):
                    d.mark(X(u)+10*(j-1),Y(val),key)
    legend(224,[('epa','Quadratic'),('recon','Michaelis–Menten'),('ap','Monotone GAM')])
    d.finish()


def weighted(g,activity,factor):
    mass=g.so2.to_numpy()*factor
    weights=g[activity].to_numpy()
    v=mass/weights
    order=np.argsort(v)
    cum=np.cumsum(weights[order])/weights.sum()
    lo,hi=v[order][np.searchsorted(cum,[.25,.75])]
    return (mass.sum()/weights.sum(),lo,hi)


def annual():
    if (BASE/'data/Figure_S6_annual.csv').is_file() and not (BASE/'data/facility-attributes-1995-2020-CAMPD.csv').is_file():
        t=d.table('Figure_S6_annual.csv')
        assert len(t)==72 and t.loc[t.group.eq('national'),'n'].sum()==8552
        t.to_csv(d.OUT/'Figure_S6_annual.csv',index=False)
        return t
    from campd_s6 import run
    f,check=run()
    assert f.shape[0]==8552 and f.Year.between(1997,2020).all()
    assert (f.gen.gt(0)&f.heat.gt(0)&f.so2.ge(0)).all()
    rows=[]
    for yr,g in f.groupby('Year'):
        for key,a in [('national',g),('without',g[~g.control]),('with',g[g.control])]:
            rows.append((yr,key,len(a),*weighted(a,'gen',907.18474),*weighted(a,'heat',2000)))
    fields='year group n ef ef25 ef75 rate rate25 rate75'.split()
    t=pd.DataFrame(rows,columns=fields)
    assert len(t)==72
    joined=t.merge(check,on=['year','group'],validate='1:1',suffixes=('_plot','_table'))
    assert len(joined)==72
    for field in ['n','ef','rate']:
        assert np.allclose(joined[field+'_plot'],joined[field+'_table'],rtol=1e-10)
    t.to_csv(d.OUT/'Figure_S6_annual.csv',index=False)
    return t


def s6():
    t=annual()
    d.start('Figure_S6',464)
    for i in range(3):
        x,y,w,h=[(46,19,207,163),(319,19,207,163),(46,238,480,166)][i]
        d.tag('abc'[i],270 if i==1 else 0,219 if i==2 else 0)
        ylab='SO|_2| emission rate (lb MMBtu|^−1|)' if i==1 else EF
        yrange=[8.1,1.65,9.6][i]
        ticks=[range(0,9,2),np.arange(0,1.61,.4),range(0,10,2)][i]
        xticks=[1997,2000,2005,2010,2015,2020]
        X,Y=d.axes(x,y,w,h,(1996.55,2020.45),(0,yrange),xticks,ticks,'Year',ylab,
                   yformat=lambda v:f'{v:g}',offset=30 if i==1 else 24)
        colname='rate' if i==1 else 'ef'
        groups=['national'] if i<2 else ['without','with']
        lines=[]
        d.clip(x,y,w,h)
        for j,group in enumerate(groups):
            u=t[t.group==group]
            lo=u[colname+'25'].to_numpy()
            hi=u[colname+'75'].to_numpy()
            assert hi.max()<yrange and lo.min()>=0
            pts=[(X(yr),Y(v)) for yr,v in zip(u.year,hi)]
            pts+=[(X(yr),Y(v)) for yr,v in reversed(list(zip(u.year,lo)))]
            d.c.saveState()
            fillpath(pts,['#A5A5A5',d.blue][j],.38 if j==0 else .16)
            d.c.restoreState()
            lines.append((u.year,u[colname],['epa','recon'][j]))
        d.c.restoreState()
        for args in lines:
            series(X,Y,*args)
    legend(449,[('epa','No unit reported SO|_2| controls'),('recon','At least one unit reported SO|_2| controls')])
    d.finish()


def s7():
    z=d.table('Figure_S7_values.csv')
    assert np.allclose(z.high_pwe-z.other_pwe,z.difference)
    d.start('Figure_S7',238)
    for i in range(2):
        d.tag('ab'[i],270*i)
        x,y,w,h=48+270*i,19,207,160
        lim=[(-.07,3.35),(-.82,.55)][i]
        ticks=[[0,1,2,3],[-.8,-.6,-.4,-.2,0,.2,.4]][i]
        label=['Coal PM|_2.5| PWE (µg m|^−3|)','Difference in PWE (µg m|^−3|)'][i]
        X,Y=d.axes(x,y,w,h,(1956,2024),lim,z.year,ticks,'Year',label,
                   yformat=lambda v:f'{v:g}'.replace('-','−'),offset=[24,32][i])
        if i==0:
            series(X,Y,z.year,z.other_pwe,'epa')
            series(X,Y,z.year,z.high_pwe,'recon')
        else:
            d.rule([(x,Y(0)),(x+w,Y(0))],'#808080',1.05,[4,3])
            for yr,lo,hi in zip(z.year,z.lower,z.upper):
                d.rule([(X(yr),Y(lo)),(X(yr),Y(hi))],d.black,1.05)
                for val in [lo,hi]:d.rule([(X(yr)-2.6,Y(val)),(X(yr)+2.6,Y(val))],d.black,.86)
            series(X,Y,z.year,z.difference,'epa')
    d.c.saveState()
    d.c.translate(-118,0)
    legend(224,[('epa','Poverty <20%'),('recon','Poverty ≥20%')],gap=9)
    d.c.restoreState()
    d.path('epa',[(355,224),(385,224)])
    d.mark(370,224,'epa')
    d.lab(394,227.15,'≥20% minus <20%',d.small,'left')
    d.finish()


def s8():
    z=d.table('local_100km.csv')
    assert z.in_all_six.eq(36).all() and list(z.year)==YEARS
    d.start('Figure_S8',279)
    x,y,w,h=56,12,460,194
    X,Y=d.axes(x,y,w,h,XPERIOD,(0,.106),YEARS,np.arange(0,.101,.02),
               None,'Mean contribution within 100 km (µg m|^−3|)',
               yformat=lambda v:f'{v:.2f}' if v else '0',offset=35)
    for yr,n in zip(z.year,z.eligible):
        d.lab(X(yr),y+h+24.6,f'({n})',d.small)
    d.lab(x+w/2,y+h+38,'Year')
    series(X,Y,z.year,z['mean'],'epa')
    series(X,Y,z.year,z.mean_same_sites,'recon')
    legend(265,[('epa','All eligible sites'),('recon','36 sites in all six years')])
    d.finish()


def s9():
    # Use the full holdout for scatterplots and matched generation for annual mass.
    observations=d.table('TableS4_holdout_predictions.csv').replace({'pollutant':{'NOX':'NOx'}})
    if (BASE/'data/Figure_S9_annual_million_short_tons.csv').is_file() and 'facility_id' not in observations:
        annual=d.table('Figure_S9_annual_million_short_tons.csv').set_index(['pollutant','Year'])
    else:
        facility=d.table('annual-emissions-facility-aggregation-1995-2020-CAMPD.csv')
        data=observations.merge(facility[['Facility ID','Year','Gross Load (MWh)']],left_on=['facility_id','Year'],right_on=['Facility ID','Year'],validate='m:1')
        data=data.loc[data.Year.between(1997,2020)&(data['Gross Load (MWh)']>0)].copy()
        for k in ['observed','predicted']:
            data[k]=data[k+'_EF_g_per_kWh']*data['Gross Load (MWh)']*1000/907184.74/1e6
        annual=data.groupby(['pollutant','Year'])[['observed','predicted']].sum()
    annual.to_csv(d.OUT/'Figure_S9_annual_million_short_tons.csv')
    d.start('Figure_S9',7.1*72)
    for j,pol in enumerate(['SO2','NOx']):
        x=57.55+270*j; y=21.22; w=189.44
        d.tag('ab'[j],270*j)
        d.lab(x+w/2,y-9,d.chem(pol))
        z=observations.loc[observations.pollutant==pol]
        obs=z.observed_EF_g_per_kWh.values
        pred=z.predicted_EF_g_per_kWh.values
        assert np.isfinite(obs+pred).all() and np.min([obs,pred])>=0
        r2=1-((pred-obs)**2).sum()/((obs-obs.mean())**2).sum()
        nme=abs(pred-obs).sum()/obs.sum()*100
        nmb=(pred-obs).sum()/obs.sum()*100
        metrics=[round(r2,3),round(nme,1),round(nmb,1)]
        assert np.isfinite(metrics).all()
        print(pol, "holdout R², NME (%), NMB (%)", metrics)
        lim=10
        assert max(obs.max(),pred.max())<=lim
        vals=[0,2.5,5,7.5,10]
        units_ef=' (g kWh|^−1|)'
        X,Y=d.axes(x,y,w,w,(0,lim),(0,lim),vals,vals,'Observed emission factor'+units_ef,'Predicted emission factor'+units_ef,lambda v:f'{v:.1f}',lambda v:f'{v:.1f}',offset=30)
        d.clip(x,y,w,w)
        d.rule([(x,y+w),(x+w,y)],'#595959',.65*d.unit,[4*.65*d.unit]*2)
        d.c.setFillColor(HexColor(d.blue));d.c.setFillAlpha(.18)
        for a,b in zip(X(obs),Y(pred)):d.c.circle(a,d.H-b,1.43,stroke=0,fill=1)
        d.c.restoreState()
        d.frame(x,y,w,w)
        labels=[f'R² = {r2:.3f}',f'NME = {nme:.1f}%',f'NMB = {nmb:.1f}%'.replace('-','−')]
        d.box(x+7.4,y+7.4,max(d.width(t,d.small) for t in labels)+7.7,38.7,'#FFFFFF',d.black,.25*d.unit,2.2)
        for i,t in enumerate(labels):d.lab(x+11.1,y+17.2+11.6*i,t,d.small,ha='left')
        d.tag('cd'[j],270*j,d.firstrow)
        y+=d.firstrow
        d.lab(x+w/2,y-9,d.chem(pol))
        series1=annual.loc[pol]
        assert list(series1.index)==list(range(1997,2021))
        X,Y=d.axes(x,y,w,w,(1996,2021),(0,series1.max().max()*1.07),[2000,2005,2010,2015,2020],[[0,.5,1],[0,.3,.6,.9]][j],'Year','Annual emissions (million short tons yr|^−1|)',yformat=lambda v:f'{v:.1f}',offset=25)
        for k,v in [('epa','observed'),('recon','predicted')]:
            nodes=list(zip(X(series1.index.to_numpy()),Y(series1[v].values)))
            d.path(k,nodes)
            for u,q in nodes:d.mark(u,q,k)
    for k,v,x in [('epa','CAMPD',191),('recon','XGBoost',272)]:
        cy=d.H-13.36
        d.path(k,[(x,cy),(x+30,cy)])
        d.mark(x+15,cy,k);d.lab(x+35,cy+3.15,v,d.small,'left')
    d.finish()


if __name__=='__main__':
    functions={str(i):f for i,f in enumerate([s1,s2,s3,s4,s5,s6,s7,s8,s9],start=1)}
    keys=sys.argv[1:] or list(functions)
    for k in keys:
        functions[k]()
