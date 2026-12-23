"""Supporting figures for the power plant manuscript, using the main figure theme.

From si-figures, run python source/draw_si.py for S1–S9. Optional arguments
are figure numbers. For example, append 2 3 4 to render only those figures.
The data directory contains CSVs and the archived display paths for S2–S4.
No model training, parameter estimation or changes to inventory values occur here.
"""
import gzip
import json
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
            assert np.isclose(a.sum(),100)
            scale=np.sqrt(a.clip(upper=.15)/.15)
        else:
            assert a.notna().all()
            scale=a.clip(upper=8)/8
        colors={g:missing if pd.isna(v) else col.to_hex(cm(v)) for g,v in scale.items()}
        d.polygons(X,Y,colors,True,None,.16)
        d.polygons(X,Y,None,False,'#5f6772',.24)
    if shares:
        d.lab(163,240.4,'Share of national PWE (%)',ha='right')
        ticks=[0,.01,.04,.09,.15]
        d.colorbar(177,234,203,8,cm,np.sqrt(np.array(ticks)/.15),['0','0.01','0.04','0.09','≥0.15'])
        d.box(414,234,13,8,missing,'#717980',.45)
        d.lab(433,240.4,'No population data',d.small,'left')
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


def archive(n):
    # These are graphical outlines in the coordinate system of each original
    # panel. They cannot be used for inference or to regenerate numeric tables.
    with gzip.open(BASE/'data'/f'S{n}_paths.json.gz','rt') as f:
        return json.load(f)


def artwork(panel,x,y,w,h,srcw,srch,palette,edges):
    d.clip(x,y,w,h)
    d.c.setLineJoin(1)
    for paths,color,edge in zip(panel,palette,edges):
        p=d.c.beginPath()
        for pts in paths:
            p.moveTo(x+pts[0][0]*w/srcw,d.H-y-pts[0][1]*h/srch)
            for u,v in pts[1:]:
                p.lineTo(x+u*w/srcw,d.H-y-v*h/srch)
            p.close()
        d.c.setFillColor(HexColor(color))
        d.c.setStrokeColor(HexColor(color))
        d.c.setLineWidth(edge)
        d.c.drawPath(p,stroke=int(edge>0),fill=1,fillMode=0)
    d.c.restoreState()
    d.frame(x,y,w,h)


def s2():
    d.start('Figure_S2',400)
    # Grid intercepts and tick spacings from the archived equal-aspect panels.
    spec=[(120.7,2,3,0),(64.6,.1,6,1),(123.75,.1,3,1),
          (67.1,2.5,6,1),(66.25,.025,6,3),(100.7,.2,4,1)]
    for i,panel in enumerate(archive(2)):
        r,j=divmod(i,3)
        x,y,w=57+166*j,21.22+178*r,132
        d.tag('abcdef'[i],x-33,178*r)
        d.lab(x+w/2,y-9,['Coal','Gas','Oil'][j]+' '+d.chem(['NOx','SO2'][r]))
        dx,inc,n,dec=spec[i]
        # Thin crowded ticks without changing limits.
        ticks=[k*inc for k in range(n) if i!=4 or k%2==0]
        fmt=lambda v:f'{v:.{dec}f}'.rstrip('0').rstrip('.') if dec else str(int(v))
        limits=(-.02/1.075*355*inc/dx,1.055/1.075*355*inc/dx)
        d.axes(x,y,w,w,limits,limits,ticks,ticks,None,None,fmt,fmt)
        d.rule([(x,y+w),(x+w,y)],'#535353',1.14,[4.4,4.4])
        artwork(panel,x,y,w,w,355,355,[d.blue,d.orange],[0,0])
    unit=' (million metric tons yr|^−1|)'
    d.lab(13,177,'Other inventory emissions'+unit,rot=90)
    d.lab(289,359,'CAMPD emissions'+unit)
    legend(385,[('egrid','eGRID'),('nei','NEI'),('equal','1:1 agreement')])
    d.finish()


def s3():
    d.start('Figure_S3',608)
    labels='RFCW SRSO SRTV MROW SRVC ERCT RFCE NWPP SRMW SPSO AZNM RFCM'.split()
    # Source units per major tick, source pixel spacing, and number of intervals.
    ticks=[(1,51.4,5),(2,87.83,3),(2,100.5,2),(1,62,4),(2,78,3),(1,72.6,3),
           (2,90,3),(1,79.7,3),(1,53.98,5),(1,61.4,4),(1,97.5,2),(1,54.45,5)]
    for i,panel in enumerate(archive(3)):
        r,j=divmod(i,3)
        x,y,w,h=45+166*j,21.22+137*r,145,104
        d.tag('abcdefghijkl'[i],x-24,137*r)
        d.lab(x+w/2,y-9,labels[i])
        dv,dy,n=ticks[i]
        d.axes(x,y,w,h,(1995.5,2020.5),(0,286*dv/dy),[1996,2004,2012,2020],
               [k*dv for k in range(n+1)],None,None,
               xformat=str if r==3 else lambda v:'',xgrid=False)
        artwork(panel,x,y,w,h,367.5,286,[d.black,d.blue],[.19,.48])
    d.lab(13,278,EF,rot=90)
    d.lab(283,563,'Year')
    legend(589,[('epa','Observed'),('recon','XGBoost fit')])
    d.finish()


def s4():
    d.start('Figure_S4',433)
    spec=[(400.9,99.75,2500,4),(401,98.5,1000,4),(401,85.5,100,4),(401,140.3,200,2)]
    for i,panel in enumerate(archive(4)):
        r,j=divmod(i,2)
        x,y,w,h=66+251*j,21.22+187*r,208,152
        d.tag('abcd'[i],x-43,187*r)
        d.lab(x+w/2,y-9,['SO|_2','NO|_x','Primary PM|_2.5','Primary PM|_10'][i])
        z,dy,dv,n=spec[i]
        d.axes(x,y,w,h,(2001.78,2024.22),((z-407)*dv/dy,z*dv/dy),
               [2002,2006,2010,2014,2018,2022],[k*dv for k in range(n+1)],None,None,
               yformat=lambda v:f'{v:,}',xgrid=False)
        artwork(panel,x,y,w,h,575,407,FUELS,[0,.1,.1,.1,.15])
    d.lab(13,191,'Emissions (10|^3| metric tons yr|^−1|)',rot=90)
    d.lab(295,387,'Year')
    legend(413,list(enumerate(['Coal','Natural gas','Oil','Biomass','Other'])),gap=11)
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
