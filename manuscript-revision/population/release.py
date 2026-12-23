"""Build Data S1 from the checked results. Withhold the source archives and raw census extract."""
from pathlib import Path
import pandas as pd, numpy as np
from shutil import copyfile
import gzip, sys
project=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1])
dest=project/'results'
dest.mkdir(exist_ok=True)
m=project/'main-figures';s=project/'si-figures';poverty=project/'figure-s7'
def save(z,n):
    t=z.to_csv(index=False).encode()
    if len(t)>90000:
        t=gzip.compress(t,compresslevel=9,mtime=0)
        n+='.gz'
    (dest/n).write_bytes(t)
def copy(f):
    copyfile(f,dest/f.name)
for stem in ('training','calibrations','deletion','high_tail','archive_check','transfer','geography_sensitivity','state_mass_balance','state_sensitivity','site_year'):
    f=src/(stem+'.csv')
    if stem=='site_year':save(pd.read_csv(f),f.name)
    else:copy(f)
for n in ['county_states','national_pwe_by_year','rank_comparison','Figure2a_national_short_tons','Figure2b_by_fuel_short_tons','epa_utility_coal','coal_inventory_vs_hyads','Figure4_regional_statistics']:
    copy(m/'data'/(n+'.csv'))
for y in [1980,1990]:
    n=f'Figure4_matched_monitor_data_{y}.csv'
    save(pd.read_csv(m/'data'/n),n)
for n in ['boundaries.csv.gz','state_boundaries_2020_albers.csv.gz']:copy(m/'data'/n)
for n in ['State_peak_comparison','TOC_coal_SO2_comparison','TOC_ranked_site_share']:copy(m/'output'/(n+'.csv'))
for n in ['Figure_S7_values','Figure_S7_2025_only','Figure_S7_2022_edition_sensitivity']:copy(poverty/(n+'.csv'))
for n in ['local_100km','state_contributions']:copy(s/'data'/(n+'.csv'))
for n in ['Figure_S6_annual','S6_annual_totals','Table_S6','Table_S6_groups','Figure_S9_annual_million_short_tons','S6_reference_tests']:copy(s/'output'/(n+'.csv'))
rank=pd.read_csv(m/'data/ranked_sites_Lucas.csv').drop(columns=['lat','lon'])
save(rank,'ranked_sites_Lucas.csv')
coal=pd.read_csv(m/'data/coal_records.csv')
save(coal.groupby(['year','sector','applied'],as_index=False).SO2.sum(),'coal_by_sector.csv')
v=pd.read_csv(s/'data/TableS4_holdout_predictions.csv')
save(v[['pollutant','observed_EF_g_per_kWh','predicted_EF_g_per_kWh']],'holdout_pairs.csv')
g=pd.read_csv(src/'unmatched_county_resolution.csv')
save(g[['year','GISJOIN','STATE','COUNTY','target','weight','weight_area']],'unmatched_links.csv')
x=pd.read_csv(s/'data/county_contributions.csv')
save(x[['geoid','state_name','county_name']].drop_duplicates().sort_values('geoid'),'county_names.csv')
x=x.sort_values(['year','geoid'])[['geoid','year','pm25','population']]
x['weight']=x.population/x.groupby('year').population.transform('sum')
save(x.drop(columns='population'),'county_panel.csv')
# Publish derived shares only. Never copy nominal NHGIS inputs.
save(pd.read_csv(poverty/'Figure_S7_classified_panel.csv'),'poverty_groups.csv')
if len(sys.argv)>2:copyfile(sys.argv[2],dest/'oil_scope_1990.csv')
