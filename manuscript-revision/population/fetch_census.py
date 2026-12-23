"""Retrieve Census 2010 PL geoheaders and 2010–2020 block relationship files."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from zipfile import ZipFile,is_zipfile
import subprocess,sys,csv,time,hashlib
root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
states="""01 AL Alabama
04 AZ Arizona
05 AR Arkansas
06 CA California
08 CO Colorado
09 CT Connecticut
10 DE Delaware
11 DC District_of_Columbia
12 FL Florida
13 GA Georgia
16 ID Idaho
17 IL Illinois
18 IN Indiana
19 IA Iowa
20 KS Kansas
21 KY Kentucky
22 LA Louisiana
23 ME Maine
24 MD Maryland
25 MA Massachusetts
26 MI Michigan
27 MN Minnesota
28 MS Mississippi
29 MO Missouri
30 MT Montana
31 NE Nebraska
32 NV Nevada
33 NH New_Hampshire
34 NJ New_Jersey
35 NM New_Mexico
36 NY New_York
37 NC North_Carolina
38 ND North_Dakota
39 OH Ohio
40 OK Oklahoma
41 OR Oregon
42 PA Pennsylvania
44 RI Rhode_Island
45 SC South_Carolina
46 SD South_Dakota
47 TN Tennessee
48 TX Texas
49 UT Utah
50 VT Vermont
51 VA Virginia
53 WA Washington
54 WV West_Virginia
55 WI Wisconsin
56 WY Wyoming"""
jobs=[]
for row in states.splitlines():
 st,ab,name=row.split()
 jobs.extend([(st+'pl.zip',f'https://www2.census.gov/census_2010/01-Redistricting_File--PL_94-171/{name}/{ab.lower()}2010.pl.zip'),(st+'rel.zip',f'https://www2.census.gov/geo/docs/maps-data/data/rel2020/t10t20/TAB2010_TAB2020_ST{st}.zip')])
def get(job):
 name,url=job
 p=root/name
 if not is_zipfile(p):
  tmp=p.with_suffix('.part')
  r=subprocess.run(['curl','--fail','-sLS','--retry','1','--max-time','210',url,'-o',str(tmp)])
  if r.returncode or not is_zipfile(tmp):
   print('MISSING',name,flush=True);return [name,url,'missing']
  tmp.replace(p)
 print('OK',name,p.stat().st_size,flush=True)
 return [name,url,hashlib.sha256(p.read_bytes()).hexdigest()]
with ThreadPoolExecutor(5)as pool:
 rows=list(pool.map(get,jobs))
with (root/'sources.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['file','source','sha256']);w.writerows(rows)
assert not any(x[-1]=='missing'for x in rows)
