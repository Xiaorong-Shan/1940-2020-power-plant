"""Recreate Figures 1–5 and the table of contents graphic.

Run "python source/draw.py" in the main-figures folder. To render only selected
figures, append one or more keys such as "1 4 ga". Place the tabular inputs
in data/ alongside source/. Figures and checks are written to output/.
The code uses Python 3.11+, numpy, pandas, scipy, matplotlib, reportlab and
Ghostscript (gs). The DPI environment variable controls PNG resolution.

1   TableS4_holdout_predictions.csv and the 1995–2020 CAMPD facility CSV
2   Figure2a_national_short_tons.csv and Figure2b_by_fuel_short_tons.csv
3   County fields, population, state codes, national PWE and boundary tables
4   Matched monitor and regional statistics tables and state boundaries
5   Ranked site contributions and the ranking comparison table
ga  County exposure inputs, state boundaries, coal inventory, HyADS assignments
    and the utility coal series in EPA-454/R-00-002, Table 3-4

Coordinates use points from the upper left of the canvas. The regular figure
style follows the original 7.5-inch ggplot2/grid Figure 1. The TOC canvas
has the final dimensions of 3.25 by 1.75 inches.
"""
import csv
import math
import os
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib import colors as col, colormaps
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfgen import canvas

BASE = Path(__file__).resolve().parents[1]
OUT = BASE / 'output'
TMP = BASE / 'working'
TMP.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)


def read(file):
    with (BASE/"data"/file).open(encoding='utf-8-sig') as f:
        return [{key:(v if key=='fuel' else float(v)) for key,v in r.items()} for r in csv.DictReader(f)]
# R's standard PDF device maps "sans" to Helvetica. Its line unit is 1/96 inch.
W=7.5*72
firstrow=7.1*72/2.11
tagX=.015*W/2
tagBaseline=.005*firstrow+7.14
unit=72.27/25.4*72/96
stroke=.9*unit
grid=.3*unit
ticks=.35*unit
border=.45*unit
tick_len=.15*72/2.54
legend_key=1.3*72/2.54
black="#000000";blue="#3B6FB6";orange="#D55E00";grey="#E5E5E5"
font='Helvetica'
small=9.3


def start(name,height,w=W):
    global c,H,fig
    fig=name
    H=height
    c=canvas.Canvas(str(TMP/(name+'.pdf')),pagesize=(w,H),invariant=1,pageCompression=1)
    c.setTitle(name.replace('_',' ')+' | U.S. power plant emissions and exposure')
    c.setAuthor('Shan et al.')


def finish():
    c.showPage()
    c.save()
    pdf=OUT/(fig+'.pdf')
    subprocess.run(['gs','-q','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite','-dAutoRotatePages=/None','-dEmbedAllFonts=true','-dSubsetFonts=true','-dDownsampleColorImages=false','-sOutputFile='+str(pdf),'-c','<</NeverEmbed []>> setdistillerparams','-f',str(TMP/(fig+'.pdf'))],check=True)
    dpi=int(os.getenv("DPI","450"))
    def render(device,dpi,output):
        subprocess.run(['gs','-q','-dNOPAUSE','-dBATCH','-dGraphicsAlphaBits=4','-dTextAlphaBits=4','-sDEVICE='+device,'-r'+str(dpi),'-sOutputFile='+str(output),str(pdf)],check=True)
    render('png16m',dpi,OUT/(fig+'.png'))
    if fig=="Graphical_Abstract":
        render('tiff24nc',300,OUT/(fig+'.tif'))
    print(fig, "ready",flush=True)


def rule(nodes,color,lw,dash=None,cap=0):
    c.saveState()
    c.setStrokeColor(HexColor(color));c.setLineWidth(lw)
    c.setLineCap(cap);c.setLineJoin(1)
    if dash: c.setDash(dash)
    p=c.beginPath();p.moveTo(nodes[0][0],H-nodes[0][1])
    for x,y in nodes[1:]:p.lineTo(x,H-y)
    c.drawPath(p,stroke=1,fill=0);c.restoreState()


def segments(s,size):
    # Same relative 0.7 scale and offsets used for plotmath subscripts.
    parts=[]
    for part in s.split('|'):
        if part.startswith('_'):parts.append((part[1:],max(size*.7,6),-.206*size))
        elif part.startswith('^'):parts.append((part[1:],max(size*.7,6),.46*size))
        elif part:parts.append((part,size,0))
    return parts


def width(s,size=10):
    return sum(stringWidth(t,font,f) for t,f,y in segments(s,size))


def lab(x,y,s,size=10,ha='center',rot=0,ink=black):
    s=str(s)
    c.saveState();c.translate(x,H-y)
    if rot:c.rotate(rot)
    x0=-width(s,size)*{'center':.5,'left':0,'right':1}[ha]
    c.setFillColor(HexColor(ink))
    for txt,fs,dy in segments(s,size):
        c.setFont(font,fs)
        c.drawString(x0,dy,txt)
        x0+=stringWidth(txt,font,fs)
    c.restoreState()


def chem(key):return 'SO|_2' if key=='SO2' else 'NO|_x'


def mark(x,y,key):
    c.saveState()
    clr={'epa':black,'recon':blue,'ap':orange,'sens':blue}[key]
    c.setFillColor(HexColor(clr if key!='sens' else '#FFFFFF'))
    c.setStrokeColor(HexColor(clr));c.setLineWidth(.93);c.setLineJoin(0)
    if key=='epa':c.circle(x,H-y,2.15,stroke=0,fill=1)
    elif key=='ap':c.rect(x-1.95,H-y-1.95,3.9,3.9,stroke=0,fill=1)
    else:
        radius=3.25 if key=='recon' else 3.05
        p=c.beginPath();p.moveTo(x,H-y+radius*1.1547)
        p.lineTo(x-radius,H-y-radius*.57735);p.lineTo(x+radius,H-y-radius*.57735);p.close()
        c.drawPath(p,stroke=int(key=='sens'),fill=1)
    c.restoreState()


def path(key,nodes):
    if key=='epa':rule(nodes,black,stroke)
    if key=='recon':rule(nodes,blue,stroke,[4*stroke,4*stroke])
    if key=='ap':rule(nodes,orange,stroke,[stroke,3*stroke])


def panel(x,y,w,h,records,pol,ytop,yticks,decimals,main=False,ytitle=None,xtitle=True,show_sens=False):
    years = list(range(1940, 2000, 10))
    pad=3.4 if main else 4.10
    # Reserve just enough room to keep very low gas points above the axis.
    extra=2.55 if (not main and records[0]['fuel']=='Gas' and pol=='SO2') else 0
    X=lambda yr:x+w*(yr-1940+pad)/(50+2*pad)
    Y=lambda val:y+h-extra-val*(h-extra)/ytop
    for yr in years:
        xp=X(yr)
        rule([(xp,y),(xp,y+h)],grey,grid)
        rule([(xp,y+h),(xp,y+h+tick_len)],black,ticks)
        if xtitle:lab(xp,y+h+12.95,str(yr),small)
    for val in yticks:
        yp=Y(val)
        if val:rule([(x,yp),(x+w,yp)],grey,grid)
        rule([(x-tick_len,yp),(x,yp)],black,ticks)
        lab(x-tick_len-2.05,yp+3.18,f'{val:.{decimals}f}',small,'right')
    if main:lab(x+w/2,y-9.0,chem(pol))
    if xtitle:lab(x+w/2,y+h+24.55,'Year')
    if ytitle:lab(x-(24.8 if main else 22.9),y+h/2,ytitle,rot=90)
    paths={}
    if main:paths['epa']='EPA_'+pol
    paths['ap']='AP42_'+pol
    paths['recon']='NOx_coal1992' if pol=='NOx' else 'SO2'
    curves={}
    for key,col in paths.items():
        dots=[(X(i['year']),Y(i[col]/1e6)) for i in records]
        assert all(y<yp<y+h for xp,yp in dots)
        curves[key]=dots
        path(key,dots)
    for key,dots in curves.items():
        for xp,yp in dots:mark(xp,yp,key)
    if show_sens:
        mark(X(1990),Y(records[-1]['NOx_coal2003']/1e6),'sens')
    # On the R device the panel border is clipped by the plotting region.
    # The theme_classic axis line reinforces the lower and left edges.
    rule([(x,y+border/4),(x+w-border/4,y+border/4),(x+w-border/4,y+h)],black,border*.5)
    rule([(x,y),(x,y+h),(x+w,y+h)],black,border)


def legend(cy):
    items=[('epa','EPA inventory'),('recon','Reconstruction'),('ap','AP-42 benchmark'),('sens','2003 NO|_x| factors')]
    space=8;lead=4.7
    ww=sum(width(s,small)+legend_key+lead for k,s in items)+space*(len(items)-1)
    x=(W-ww)/2
    for k,s in items:
        path(k,[(x+legend_key*.10,cy),(x+legend_key*.90,cy)])
        mark(x+legend_key/2,cy,k)
        lab(x+legend_key+lead,cy+3.15,s,small,'left')
        x+=legend_key+lead+width(s,small)+space


def f2():
    national=read("Figure2a_national_short_tons.csv")
    fuel=read("Figure2b_by_fuel_short_tons.csv")
    years=list(range(1940,2000,10))
    series={"Coal":"Coal","Gas":"Natural gas","Oil":"Fuel oil"}
    fl={k:sorted([v for v in fuel if v["fuel"]==k],key=lambda r:r['year']) for k in series}
    for rows in [national,*fl.values()]:
        assert [v['year'] for v in rows]==years
    for i,record in enumerate(national):
        for field in ('SO2','NOx_coal1992','NOx_coal2003','AP42_SO2','AP42_NOx'):
            assert math.isclose(record[field],sum(rows[i][field] for rows in fl.values()),rel_tol=1e-10)
        assert i==5 or record['NOx_coal1992']==record['NOx_coal2003']

    start('Figure_2',8.05*72)
    # Keep (a) and (b) as the national and fuel-specific groups cited in the text.
    # Match Figure 1's outer tag inset and its two-column annual-emissions panels.
    lab(tagX,tagBaseline,'(a)',ha='left')
    lab(tagX,firstrow+tagBaseline,'(b)',ha='left')
    unit_txt=' (million short tons yr|^−1|)'
    for j,pol in enumerate(['NOx','SO2']):
        ypar=[(8.65,[0,2,4,6,8],0),(35.9,[0,5,10,15,20,25,30,35],0)][j]
        panel(57.55+270*j,21.22,189.44,189.44,national,pol,*ypar,main=True,ytitle='Annual emissions'+unit_txt,show_sens=(j==0))
    config=[
        [(7.18,[0,2,4,6],0),(.65,[0,.2,.4,.6],1),(.53,[0,.1,.2,.3,.4,.5],1)],
        [(34.4,[0,10,20,30],0),(.041,[0,.01,.02,.03,.04],2),(3.18,[0,1,2,3],0)]]
    for j,(k,head) in enumerate(series.items()):
        x=55.65+j*163.0
        w=135.7
        y0=firstrow+21.2
        lab(x+w/2,y0-9.0,head)
        for row,pol in enumerate(['NOx','SO2']):
            panel(x,y0+row*135.1,w,121.75,fl[k],pol,*config[row][j],
                  ytitle=chem(pol)+'|'+unit_txt if j==0 else None,xtitle=(row==1),
                  show_sens=(j==0 and row==0))
    legend(H-13.36)
    finish()


def table(name):
    return pd.read_csv(BASE/'data'/name)


def tag(letter,x=0,y=0):
    lab(x+tagX,y+tagBaseline,'('+letter+')',ha='left')


def box(x,y,w,h,fc,ec=None,lw=.7,r=0):
    c.saveState()
    c.setLineWidth(lw)
    if fc:c.setFillColor(HexColor(fc))
    if ec:c.setStrokeColor(HexColor(ec))
    c.roundRect(x,H-y-h,w,h,r,stroke=int(bool(ec)),fill=int(bool(fc)))
    c.restoreState()


def circle(x,y,r,fc,ec=None,lw=.7):
    c.saveState()
    if fc:c.setFillColor(HexColor(fc))
    if ec:c.setStrokeColor(HexColor(ec))
    c.setLineWidth(lw)
    c.circle(x,H-y,r,stroke=int(bool(ec)),fill=int(bool(fc)))
    c.restoreState()


def frame(x,y,w,h):
    rule([(x,y+border/4),(x+w-border/4,y+border/4),(x+w-border/4,y+h)],black,border*.5)
    rule([(x,y),(x,y+h),(x+w,y+h)],black,border)


def axes(x,y,w,h,xx,yy,xvals,yvals,xlab,ylab,xformat=str,yformat=str,offset=27,xgrid=True,ygrid=True):
    X=lambda v:x+w*(v-xx[0])/(xx[1]-xx[0])
    Y=lambda v:y+h-h*(v-yy[0])/(yy[1]-yy[0])
    for v in xvals:
        u=X(v)
        if xgrid and xx[0]<v<xx[1]:rule([(u,y),(u,y+h)],grey,grid)
        rule([(u,y+h),(u,y+h+tick_len)],black,ticks)
        lab(u,y+h+13.1,xformat(v),small)
    for v in yvals:
        u=Y(v)
        if ygrid and yy[0]<v<yy[1]:rule([(x,u),(x+w,u)],grey,grid)
        rule([(x-tick_len,u),(x,u)],black,ticks)
        lab(x-tick_len-2.05,u+3.18,yformat(v),small,'right')
    if xlab:lab(x+w/2,y+h+25.8,xlab)
    if ylab:lab(x-offset,y+h/2,ylab,rot=90)
    frame(x,y,w,h)
    return X,Y


def clip(x,y,w,h):
    c.saveState()
    p=c.beginPath();p.rect(x,H-y-h,w,h)
    c.clipPath(p,stroke=0)


def f1():
    # Use the full holdout for scatterplots and matched generation for annual mass.
    observations=table('TableS4_holdout_predictions.csv').replace({'pollutant':{'NOX':'NOx'}})
    facility=table('annual-emissions-facility-aggregation-1995-2020-CAMPD.csv')
    data=observations.merge(facility[['Facility ID','Year','Gross Load (MWh)']],left_on=['facility_id','Year'],right_on=['Facility ID','Year'],validate='m:1')
    data=data.loc[data.Year.between(1997,2020)&(data['Gross Load (MWh)']>0)].copy()
    for k in ['observed','predicted']:
        data[k]=data[k+'_EF_g_per_kWh']*data['Gross Load (MWh)']*1000/907184.74/1e6
    annual=data.groupby(['pollutant','Year'])[['observed','predicted']].sum()
    annual.to_csv(OUT/'Figure_1_annual_million_short_tons.csv')
    start('Figure_1',7.1*72)
    for j,pol in enumerate(['SO2','NOx']):
        x=57.55+270*j; y=21.22; w=189.44
        tag('ab'[j],270*j)
        lab(x+w/2,y-9,chem(pol))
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
        X,Y=axes(x,y,w,w,(0,lim),(0,lim),vals,vals,'Observed emission factor'+units_ef,'Predicted emission factor'+units_ef,lambda v:f'{v:.1f}',lambda v:f'{v:.1f}',offset=30)
        clip(x,y,w,w)
        rule([(x,y+w),(x+w,y)],'#595959',.65*unit,[4*.65*unit]*2)
        c.setFillColor(HexColor(blue));c.setFillAlpha(.18)
        for a,b in zip(X(obs),Y(pred)):c.circle(a,H-b,1.43,stroke=0,fill=1)
        c.restoreState()
        frame(x,y,w,w)
        labels=[f'R² = {r2:.3f}',f'NME = {nme:.1f}%',f'NMB = {nmb:.1f}%'.replace('-','−')]
        box(x+7.4,y+7.4,max(width(t,small) for t in labels)+7.7,38.7,'#FFFFFF',black,.25*unit,2.2)
        for i,t in enumerate(labels):lab(x+11.1,y+17.2+11.6*i,t,small,ha='left')
        tag('cd'[j],270*j,firstrow)
        y+=firstrow
        lab(x+w/2,y-9,chem(pol))
        series1=annual.loc[pol]
        assert list(series1.index)==list(range(1997,2021))
        X,Y=axes(x,y,w,w,(1996,2021),(0,series1.max().max()*1.07),[2000,2005,2010,2015,2020],[[0,.5,1],[0,.3,.6,.9]][j],'Year','Annual emissions (million short tons yr|^−1|)',yformat=lambda v:f'{v:.1f}',offset=25)
        for k,v in [('epa','observed'),('recon','predicted')]:
            nodes=list(zip(X(series1.index.to_numpy()),Y(series1[v].values)))
            path(k,nodes)
            for u,q in nodes:mark(u,q,k)
    for k,v,x in [('epa','CAMPD',191),('recon','XGBoost',272)]:
        cy=H-13.36
        path(k,[(x,cy),(x+30,cy)])
        mark(x+15,cy,k);lab(x+35,cy+3.15,v,small,'left')
    finish()


def aea(lon,lat):
 # Project the map outlines to the same EPSG:5070 coordinates as the state file.
 a=6378137;f=1/298.257222101;e=(f*(2-f))**.5
 m=lambda p:np.cos(p)/np.sqrt(1-e**2*np.sin(p)**2)
 q=lambda p:(1-e**2)*(np.sin(p)/(1-e**2*np.sin(p)**2)-np.log((1-e*np.sin(p))/(1+e*np.sin(p)))/(2*e))
 t,w=np.deg2rad([29.5,45.5]);n=(m(t)**2-m(w)**2)/(q(w)-q(t));K=m(t)**2+n*q(t)
 rho=lambda p:a*np.sqrt(K-n*q(p))/n
 theta=n*np.deg2rad(lon+96);r=rho(np.deg2rad(lat))
 return r*np.sin(theta),rho(np.deg2rad(23))-r*np.cos(theta)


@lru_cache(None)
def shapes(county=False):
    if county:
        z=table('boundaries.csv.gz')
        z=z[(z.ring==1)&(z.geoid.isin(table('county_states.csv').geoid))].copy()
        z['x'],z['y']=aea(z.lon.to_numpy(),z.lat.to_numpy())
        keys=['geoid','part']
    else:
        z=table('state_boundaries_2020_albers.csv.gz')
        keys=['state_abbr','polygon']
    v=[(k,m[['x','y']].values) for (k,p),m in z.groupby(keys,sort=False)]
    assert len(set(k for k,_ in v))==(3108 if county else 49)
    return v


def mapcoords(cx,top,w):
    s=w/4690000
    return (lambda v:cx+(v+45000)*s,lambda v:top+(3195000-v)*s)


def polygons(X,Y,colors,county=False,outline='#666666',lw=.23):
    c.saveState();c.setLineWidth(lw);c.setLineJoin(1)
    if outline:c.setStrokeColor(HexColor(outline))
    for key,p in shapes(county):
        fill=colors[key] if colors is not None else None
        if fill is not None:
            clr=HexColor(fill)
            c.setFillColor(clr)
            if not outline:c.setStrokeColor(clr)
        line=c.beginPath()
        points=zip(X(p[:,0]),H-Y(p[:,1]))
        line.moveTo(*next(points))
        for pt in points:line.lineTo(*pt)
        line.close()
        c.drawPath(line,stroke=1,fill=int(fill is not None))
    c.restoreState()


def colorbar(x,y,w,h,cm,vals,labels):
    n=256
    for i in range(n):box(x+w*i/n,y,w/n+(.68 if i<n-1 else 0),h,col.to_hex(cm(i/(n-1))))
    box(x,y,w,h,None,black,.53)
    for v,t in zip(vals,labels):
        u=x+v*w
        rule([(u,y+h),(u,y+h+3)],black,.68)
        lab(u,y+h+12.3,t,small)


def exposures():
    z=table('county_pm25_pop_1940_2020.csv')
    assert not z.duplicated(['year','geoid']).any() and (z.groupby('year').size()==3108).all()
    z=z.merge(table('county_states.csv'),on='geoid',validate='m:1')
    z['weighted']=z.pm25*z.population.fillna(0)
    g=z.groupby('year')[['weighted','population']].sum()
    pwe=g.weighted/g.population
    assert np.allclose(pwe,table('national_pwe_by_year.csv').pwe_ug_m3,atol=1e-8)
    state=z.groupby(['state_abbr','year'])[['weighted','population']].sum()
    state=(state.weighted/state.population).unstack()
    peaks=state.idxmax(axis=1)
    assert len(peaks) == 49 and peaks.notna().all()
    print("State peaks", peaks.value_counts().sort_index().to_dict())
    print("National peak year", pwe.idxmax())
    state.assign(peak_year=peaks).to_csv(OUT/'State_PWE_and_peak_year.csv')
    return z,pwe,peaks


def f3():
    z,pwe,_=exposures()
    start('Figure_3',561)
    tag('a')
    cm=colormaps['Blues']
    for j,year in enumerate(pwe.index):
        cx=102.5+(j%3)*168
        top=16.4+(j//3)*111.2
        lab(cx,top-5.2,year)
        X,Y=mapcoords(cx,top,146.7)
        t=z[z.year==year].set_index('geoid')
        colors={g:col.to_hex(cm(np.sqrt(min(v,8)/8))) for g,v in t.pm25.items()}
        polygons(X,Y,colors,True,None,.16)
        polygons(X,Y,None,False,'#5f6772',.24)
    lab(218,351.6,'County mean coal PM|_2.5| (µg m|^−3|)',ha='right')
    colorbar(231,345.2,212,8,cm,np.linspace(0,1,5),['0','0.5','2','4.5','≥8'])
    for j in (0,1):
        tag('bc'[j],270*j,376)
        x=53.9+j*270;y=388.5;w=199.5;h=140.5
        X,Y=axes(x,y,w,h,(1934,2026),[(-.25,10.6),(-.065,3.17)][j],range(1940,2021,20),[[0,2.5,5,7.5,10],[0,1,2,3]][j],'Year',['County mean','National PWE'][j]+' (µg m|^−3|)',offset=30 if j==0 else 22)
        for k in range(1950,2020,20):
            rule([(X(k),y+h),(X(k),y+h+2.5)],black,.67)
        if j==0:
            for yr in pwe.index:
                v=z[z.year==yr].pm25.to_numpy()
                q1,med,q3=np.quantile(v,[.25,.5,.75])
                lo,hi=q1-1.5*(q3-q1),q3+1.5*(q3-q1)
                inside=v[(v>=lo)&(v<=hi)]
                xx=X(yr)
                rule([(xx,Y(inside.min())),(xx,Y(inside.max()))],black,.85)
                box(xx-6,Y(q3),12,Y(q1)-Y(q3),'#d4e3f5',black,.85)
                rule([(xx-6,Y(med)),(xx+6,Y(med))],black,1.17)
                c.saveState();c.setFillColor(HexColor(black));c.setFillAlpha(.56)
                for val in v[(v<lo)|(v>hi)]:c.circle(xx,H-Y(val),.59,stroke=0,fill=1)
                c.restoreState()
        else:
            pts=list(zip(X(pwe.index.to_numpy()),Y(pwe.values)))
            rule(pts[:6],blue,stroke)
            rule(pts[5:7],blue,stroke,[3.1,2.55])
            rule(pts[6:],blue,stroke)
            for i,(a,b) in enumerate(pts):circle(a,b,2.47,blue if i<6 else '#ffffff',blue,1.12)
    finish()


def f4():
    start("Figure_4",217)
    z=table('Figure4_regional_statistics.csv')
    cm=col.LinearSegmentedColormap.from_list('correlation',['#ae570d','#ecc294','#fbf9f5','#98badf','#185899'],N=501)
    regs={k:r for r,arr in {'West':'AZ CA CO ID MT NV NM OR UT WA WY','Midwest':'IL IN IA KS MI MN MO NE ND OH SD WI','South':'AL AR DE DC FL GA KY LA MD MS NC OK SC TN TX VA WV','Northeast':'CT ME MA NH RI VT NJ NY PA'}.items() for k in arr.split()}
    for j,yr in enumerate([1980,1990]):
        tag('ab'[j],270*j)
        t=table('Figure4_matched_monitor_data_'+str(yr)+'.csv').query('included == True')
        assert t.site_id.nunique() == len(t) == z.loc[z.year == yr, 'n'].sum()
        rho=z.loc[z.year==yr].set_index('region').spearman_rho
        xx=270*j
        lab(xx+135,12.22,yr)
        lab(xx+260,12.22,'n = '+str(len(t)),small,'right')
        X,Y=mapcoords(xx+135,17.9,251.6)
        colors={st:col.to_hex(cm((rho[r]+1)/2)) for st,r in regs.items()}
        polygons(X,Y,colors,False,'#56616a',.33)
        x,y=aea(t.longitude.to_numpy(),t.latitude.to_numpy())
        for a,b in zip(X(x),Y(y)):
            circle(a,b,.78,black,'#ffffff',.16)
        for r,lon,lat in [('West',-117.3,39.6),('Midwest',-100.15,44.6),('South',-92.3,35.1),('Northeast',-70.5,37.8)]:
            u=t[t.region==r]
            assert abs(u.observed.corr(u.modeled,method='spearman')-rho[r])<1e-8
            a,b=aea(lon,lat);cx=X(a);cy=Y(b)
            if r=='Northeast':
                a1,b1=aea(-72.4,41.6)
                rule([(X(a1),Y(b1)),(cx-1,cy-4)],black,.65)
            txt=f'{rho[r]:.2f}'.replace('-','−')
            c.saveState()
            c.setLineJoin(1);c.setStrokeColor(HexColor('#ffffff'));c.setLineWidth(2.55)
            c.setFont(font,small);c.drawCentredString(cx,H-cy-3.3,txt,mode=1)
            c.restoreState()
            lab(cx,cy+3.3,txt,small)
    lab(150,194,'Spearman ρ',10,'right')
    colorbar(162,186.6,211,8.2,cm,[0,.25,.5,.75,1],['−1','−0.5','0','0.5','1'])
    circle(401,190.6,1.7,black);lab(408,193.9,'Monitoring site',small,'left')
    finish()


def f5():
    start('Figure_5',436)
    v=table('ranked_sites_Lucas.csv').sort_values('rank_pwe')
    q=table('rank_comparison.csv').query("model=='Lucas'").sort_values('cutoff_pct')
    assert v['site'].is_unique and (q.sites == len(v)).all()
    assert np.allclose(v.cumulative_pct,100*v.mean_national_ug_m3.cumsum()/v.mean_national_ug_m3.sum())
    for a in q.itertuples():
        assert math.ceil(a.cutoff_pct*len(v)/100)==a.n
        assert abs(v.head(a.n).share_pct.sum()-a.pwe_rank_share)<1e-7
        assert abs(v.nsmallest(a.n,'rank_so2').share_pct.sum()-a.emissions_rank_share)<1e-7
    tag('a');tag('b',270);tag('c',0,209)
    x=53.9;y=21.22;w=192.4;h=153
    X,Y=axes(x,y,w,h,(-1.75,101.75),(-1.75,101.75),[0,25,50,75,100],[0,25,50,75,100],'Share of sites (%)','Cumulative share of national PWE (%)',offset=30)
    rule([(X(0),Y(0)),(X(100),Y(100))],'#646464',.65*unit,[4*.65*unit]*2)
    rule(list(zip(X(np.r_[0,v.rank_pwe.to_numpy()]*100/len(v)),Y(np.r_[0,v.cumulative_pct.to_numpy()]))),blue,stroke)
    for a in q.itertuples():
        circle(X(100*a.n/len(v)),Y(a.pwe_rank_share),2.32,'#ffffff',blue,1.05)
    top=q[q.cutoff_pct==10].iloc[0]
    rule([(X(100*top.n/len(v))+3.4,Y(top.pwe_rank_share)-1),(X(20),Y(66.3))],'#555555',.65)
    tx=f'{int(top.n)} sites ({top.pwe_rank_share:.1f}%)'
    box(X(20.6),Y(66.3)-5.6,width(tx,small)+3,11.8,'#ffffff')
    lab(X(21.5),Y(66.3)+3.2,tx,small,'left')
    # Paired shares are plotted side by side because the two rankings nearly coincide.
    y=230.3;h=145.6
    cols=[blue,'#414a56']
    cuts=q.cutoff_pct.tolist()
    X,Y=axes(x,y,w,h,(-.58,4.58),(0,100),range(5),[0,20,40,60,80,100],'Highest-ranked sites (%)','Share of national PWE (%)',xformat=lambda i:str(cuts[i]),offset=30,xgrid=False)
    for ix,a in enumerate(q.itertuples()):
        for j,val in enumerate([a.pwe_rank_share,a.emissions_rank_share]):
            box(X(ix)-11.7+12.5*j,Y(val),10.9,Y(0)-Y(val),cols[j])
    frame(x,y,w,h)
    for i,(startx,txt) in enumerate([(61,'Ranked by PWE'),(155,'Ranked by SO|_2')]):
        box(startx,414.6,12,7.6,cols[i])
        lab(startx+16,421.55,txt,small,'left')
    sites=v.head(20)
    labels=sites.labels.str.split(' | ',regex=False).str[0].str.title().replace({'Gibson Sta':'Gibson'})
    x=363;y=21.22;w=164;h=354.68
    X,Y=axes(x,y,w,h,(0,41.6),(-.65,19.65),[0,10,20,30,40],[],'','')
    for i,(txt,st,val) in enumerate(zip(labels,sites.state,sites.mean_national_ug_m3)):
        lab1=txt+', '+st
        assert width(lab1,small)<x-259,lab1
        cy=Y(19-i)
        lab(x-6.4,cy+3.22,lab1,small,'right')
        rule([(x-tick_len,cy),(x,cy)],black,ticks)
        box(x,cy-5.85,X(1000*val)-x,11.7,blue)
    frame(x,y,w,h)
    lab(x+w/2,y+h+26,'Mean contribution to national PWE')
    lab(x+w/2,y+h+39,'(10|^−3| µg m|^−3|)')
    finish()


def abstract():
    # Match the coal-specific national electric-utility series in EPA-454/R-00-002,
    # Table 3-4. Omit 1990 nonutilities only for this like-for-like graphic.
    rec=table('coal_records.csv')
    inv=table('coal_inventory_vs_hyads.csv').set_index('year')
    ref=table('epa_utility_coal.csv').set_index('Year')['SO2_1000_short_tons']*1000
    applied=rec.loc[rec.applied]
    assert np.allclose(applied.groupby('year').SO2.sum(),inv.hyads_SO2)
    assert set(rec.loc[rec.sector=='nonutility','year'])=={1990}
    used=applied.loc[applied.sector!='nonutility'].groupby('year').SO2.sum()
    assert used.index.equals(ref.index) and (used <= ref).all()
    m=pd.DataFrame({'EPA_utility_coal_SO2_short_tons':ref,'HyADS_coal_SO2_excluding_nonutility_short_tons':used,'all_HyADS_coal_SO2_short_tons':inv.hyads_SO2,'ratio_percent':used/ref*100})
    m.to_csv(OUT/'TOC_coal_SO2_comparison.csv',index_label='year')
    _,_,peak=exposures()
    start('Graphical_Abstract',126,234)
    # Physical size = 3.25 by 1.75 inches, including labels.
    lab(51.8,9.4,'Coal SO|_2| emissions',8.6)
    lab(51.8,19.1,'U.S. utilities, million short tons',7.15)
    lab(173,9.4,'Year of peak exposure',8.6)
    lab(173,19.1,'Population-weighted coal PM|_2.5',7.15)
    left=20.5;scale=4.78
    total='#c7d1dd'
    for v in [0,5,10,15]:
        x=left+v*scale
        rule([(x,25),(x,95.8)],'#dce1e7',.46)
        lab(x,104.1,v,7.1)
    for i,yr in enumerate(ref.index):
        cy=30.4+11.86*i
        lab(left-3.0,cy+2.43,yr,7.0,'right')
        box(left,cy-4.1,ref[yr]/1e6*scale,8.2,total)
        box(left,cy-2.35,used[yr]/1e6*scale,4.7,blue)
    rule([(left,25),(left,96),(100,96)],'#354250',.55)
    box(5.6,113.3,9.7,6.5,total)
    lab(18.2,119,'EPA total',7.2,'left')
    box(56.1,114.4,9.7,4.3,blue)
    lab(68.6,119,'In HyADS',7.2,'left')
    X,Y=mapcoords(173.0,26.1,118.1)
    pal={1960:'#edc169',1970:'#a2d6ca',1980:'#55a8b8',1990:'#356ca7',2000:'#192f56'}
    colors={s:pal[int(t)] for s,t in peak.items()}
    polygons(X,Y,colors,False,'#ffffff',.44)
    # Mark the District of Columbia at the map scale.
    a,b=aea(-77.036,38.907)
    u,v=X(a),Y(b)
    rule([(u,v),(225,68.3)],'#4a545e',.46)
    circle(u,v,1.42,colors['DC'],'#ffffff',.39)
    lab(226.5,74.2,'DC',6.4)
    for i,yr in enumerate(pal):
        xp=128.8+i*22.15
        box(xp-10.45,103.2,20.9,6.8,pal[yr])
        lab(xp,119,yr,7)
    finish()


if __name__=='__main__':
    options={'1':f1,'2':f2,'3':f3,'4':f4,'5':f5,'ga':abstract}
    for key in sys.argv[1:] or list(options):options[key]()
