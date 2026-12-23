"""Build manuscript Figure S7 with the archived Figure 3 county concentrations and population weights."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
root=Path(__file__).resolve().parent
data=root/'data'
county=pd.read_csv(data/'Figure3_counties.csv',dtype={'geoid':str})
national=pd.read_csv(data/'Figure3_national.csv').set_index('year')
fields=dict(zip(range(1960,2021,10),['60','70','80','90','00','0711','1721']))
assert not county.duplicated(['geoid','year']).any()
def calculate(edition):
    flags=pd.read_csv(data/f'ERS_{edition}_county_flags.csv',dtype={'fips':str}).set_index('fips')
    assert flags.index.is_unique
    rows=[]
    for year, period in fields.items():
        field='hipov'+period+'c'
        if field not in flags: continue
        df=county.loc[county.year==year].copy()
        good=df.loc[df.population.gt(0)&np.isfinite(df.pm25)]
        check=national.loc[year]
        assert len(good)==check.counties_used and good.population.sum()==check.population_used
        assert np.isclose(np.average(good.pm25,weights=good.population),check.pwe_ug_m3,rtol=0,atol=1e-11)
        label=good.geoid.map(flags[field])
        classified=good.loc[label.isin([0,1])].copy()
        classified['high']=label.loc[classified.index].astype(int)
        row={'year':year,'eligible_counties':len(good),'unmatched_id':sum(label.isna()),'unclassified':sum(label.eq(-1))}
        for high,group in [(0,'other'),(1,'high')]:
            subset=classified.loc[classified.high==high]
            row[group+'_pwe']=np.average(subset.pm25,weights=subset.population)
            row[group+'_population']=int(subset.population.sum())
            row[group+'_counties']=len(subset)
        row['difference']=row['high_pwe']-row['other_pwe']
        row['population_coverage']=classified.population.sum()/good.population.sum()
        assert row['high_counties']+row['other_counties']+row['unmatched_id']+row['unclassified']==len(good)
        assert np.isclose(np.average(classified.pm25,weights=classified.population),
                           np.average([row['high_pwe'],row['other_pwe']],weights=[row['high_population'],row['other_population']]))
        rows.append(row)
    return pd.DataFrame(rows)
primary=calculate(2025)
primary.to_csv(root/'Figure_S7_values.csv',index=False)
calculate(2022).to_csv(root/'Figure_S7_2022_edition_sensitivity.csv',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(8.8,3.55),gridspec_kw={'width_ratios':[1.16,1]})
for ax in axes:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#dce5e9',lw=.6);ax.set_xticks(primary.year)
    ax.tick_params(axis='x',labelsize=8,rotation=35,length=3);ax.tick_params(axis='y',length=3)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.set_xlabel('Study year')
for col,label,color,marker in [('high_pwe','Poverty rate ≥20%','#9e4a18','o'),('other_pwe','Poverty rate <20%','#22658b','s')]:
    axes[0].plot(primary.year,primary[col],label=label,color=color,marker=marker,lw=2,ms=4)
axes[0].set_ylim(bottom=0);axes[0].set_ylabel('Population-weighted coal PM₂.₅ (µg m⁻³)')
axes[0].legend(frameon=False,fontsize=8)
axes[1].axhline(0,color='#425463',lw=.8)
axes[1].bar(primary.year,primary.difference,color=['#22658b' if v<0 else '#9e4a18' for v in primary.difference],width=5.4)
axes[1].set_ylabel('Difference (µg m⁻³)')
for axis,title in zip(axes,['(a)  Exposure by county poverty rate','(b)  High-poverty minus other counties']):
    axis.set_title(title,loc='left',fontweight='bold',fontsize=10,pad=8)
fig.tight_layout(w_pad=2)
fig.savefig(root/'Figure_S7.png',dpi=320,facecolor='white')
fig.savefig(root/'Figure_S7.pdf',facecolor='white')
