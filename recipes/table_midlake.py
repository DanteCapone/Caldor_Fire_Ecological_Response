"""Midlake bulk-deposition tables, mg element/m2/day; exact interval overlaps."""
import csv
import hashlib
from datetime import datetime
from pathlib import Path
import os
import subprocess
import re
import math

HERE = Path.cwd()
SOURCE = HERE/'data/lake_environmental_data/deposition/WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv'
OUT = HERE/'midlake_mg_rates'
OUT.mkdir(exist_ok=True)
RSCRIPT = os.environ.get('RSCRIPT', 'Rscript')
# R's installed timezone database preserves elapsed time across DST transitions.
subprocess.run([str(RSCRIPT),'-e', '''d <- read.csv('data/lake_environmental_data/deposition/WY2025_TERC_Midlake_AD_Data_FINAL_edit3.csv'); s <- as.POSIXct(d$Start_Datetime,format='%Y-%m-%d %H:%M',tz='America/Los_Angeles'); e <- as.POSIXct(d$End_Datetime,format='%Y-%m-%d %H:%M',tz='America/Los_Angeles'); write.csv(data.frame(sample_id=d$Sample_ID,start=format(s,'%Y-%m-%dT%H:%M:%S%z'),end=format(e,'%Y-%m-%dT%H:%M:%S%z')), 'midlake_mg_rates/collection_timestamps.csv',row.names=FALSE)'''],check=True)
with (OUT/'collection_timestamps.csv').open() as f: times={r['sample_id']:r for r in csv.DictReader(f)}
ANALYTES = ['NO3','NH4','DIN','TKN','TN','SRP','TP']
def dt(s):
    # Requested windows all fall within 2021 daylight-saving time (UTC-07).
    s = s if 'T' in s else s+'T00:00:00-07:00'
    return datetime.fromisoformat(re.sub(r'([+-]\d{2})(\d{2})$',r'\1:\2',s))
def days(a,b): return (b.timestamp()-a.timestamp())/86400
def number(value): return float(value) if value not in ('NA','','NaN') else math.nan
def write(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with SOURCE.open(encoding='utf-8-sig',newline='') as f: raw=list(csv.DictReader(f))
intervals=[]
for r in raw:
    t=times[r['Sample_ID']]
    s,e=dt(t['start']),dt(t['end']);duration=days(s,e)
    if duration<=0: continue
    for a in ANALYTES:
        load = (number(r['NO3_Load'])+number(r['NH4_Load'])) if a=='DIN' else (
            number(r['NO3_Load'])+number(r['TKN_Load']) if a=='TN' else number(r[a+'_Load']))
        intervals.append(dict(sample_id=r['Sample_ID'],start=s.isoformat(),end=e.isoformat(),
            collection_days=duration,nutrient=a,element='N' if a in ANALYTES[:5] else 'P',
            qa_code=r['QA_Code'],source_load_g_ha=load,interval_load_mg_m2=load*.1,
            rate_mg_m2_day=load*.1/duration))
write('all_collection_interval_rates.csv',intervals)
summaries=[];audit=[]
for window,start,end in [('table_S1_16_day','2021-08-26','2021-09-11'),
                         ('fire_period_69_day','2021-08-14','2021-10-22')]:
    s,e=dt(start),dt(end);n=days(s,e);rows=[]
    for a in ANALYTES:
        pieces=[]
        for r in intervals:
            if r['nutrient']!=a: continue
            lo,hi=max(s,dt(r['start'])),min(e,dt(r['end']))
            if hi<=lo: continue
            assert r['qa_code']=='OK', 'Do not silently gap fill or include non-OK collections.'
            assert math.isfinite(r['rate_mg_m2_day']), 'Window contains missing load.'
            ov=days(lo,hi); mass=r['rate_mg_m2_day']*ov
            pieces.append((ov,mass,r))
            audit.append(dict(window=window,**r,overlap_days=ov,allocated_load_mg_m2=mass))
        coverage=sum(v[0] for v in pieces);assert abs(coverage-n)<1e-9
        load=sum(v[1] for v in pieces);rate=load/n
        peak=max(pieces,key=lambda z:z[2]['rate_mg_m2_day'])[2]
        rows.append(dict(window=window,start_inclusive=start,end_exclusive=end,collection_days=n,
            nutrient=a,element='N' if a in ANALYTES[:5] else 'P',mean_rate_mg_m2_day=rate,
            integrated_load_mg_m2=load,total_deposition_metric_tonnes=load*490e6/1e9,
            added_concentration_13m_ug_L=load/13,
            max_overlapping_interval_rate_mg_m2_day=peak['rate_mg_m2_day'],
            peak_interval_start=peak['start'],peak_interval_end=peak['end'],observed_coverage_days=coverage))
    write(window+'_summary.csv',rows);summaries.extend(rows)
    by_a={r['nutrient']:r for r in rows}
    assert abs(by_a['DIN']['integrated_load_mg_m2']-by_a['NO3']['integrated_load_mg_m2']-by_a['NH4']['integrated_load_mg_m2'])<1e-9
    assert abs(by_a['TN']['integrated_load_mg_m2']-by_a['NO3']['integrated_load_mg_m2']-by_a['TKN']['integrated_load_mg_m2'])<1e-9
write('window_summaries.csv',summaries);write('window_overlap_audit.csv',audit)
assert abs(summaries[9]['integrated_load_mg_m2']-320.4892701540417)<1e-8
lines=['Midlake bulk-deposition rates (mg element m^-2 day^-1)',
       'N species expressed as N; SRP and TP expressed as P. DIN is included in total N.', '']
for window in ('table_S1_16_day','fire_period_69_day'):
    lines += [window,'Nutrient | Mean rate (mg m^-2 day^-1) | Total loading (tonnes) | Added concentration, 13 m (ug/L)',
              '--- | ---: | ---: | ---:']
    for r in summaries:
        if r['window']==window:
            lines.append(f"{r['nutrient']} | {r['mean_rate_mg_m2_day']:.6f} | {r['total_deposition_metric_tonnes']:.3f} | {r['added_concentration_13m_ug_L']:.4f}")
    lines.append('')
(OUT/'tables.txt').write_text('\n'.join(lines),encoding='utf-8')
(OUT/'methods.txt').write_text('''Source: unmodified midlake bulk-deposition CSV, Box file 2249346184707.
Interval source loads in g element/ha multiplied by 0.1 yield mg element/m2.
Divide by actual elapsed collection days for interval mean rates. Allocate
mass by exact interval overlap, assuming constant flux within each collection.
Compute window mean as total allocated mass divided by full window duration.
All overlapping intervals are QA OK and cover all 16/69 days; no gap filling.
The maximum interval mean is not an instantaneous or resolved daily peak.
DIN=NO3+NH4; operational TN=NO3+TKN. Do not sum DIN and TN.
16-day window: August 26-September 10 inclusive; 69-day window: August 14-
October 21 inclusive, 2021. These include background and are not source-apportioned.
Optional total tonnes assume uniform extrapolation across 490 km2; optional
added concentrations assume complete retention and uniform mixing through
13 m (volume=6.37 km3). Area/volume are not used for the measured mean rates.
The rate conversion matches the prior Table S1 companion ug/m2/day /1000.
The 69-day DIN total matches the independently verified N budget.
'''+f'Source SHA256: {hashlib.sha256(SOURCE.read_bytes()).hexdigest()}\n',encoding='utf-8')
print('\n'.join(lines))

"""Format the verified midlake summaries as Table S2, preserving unit provenance."""
import csv
import math
from pathlib import Path

H=Path.cwd()
OUT=H/'midlake_mg_rates'
labels={'NO3':'NO₃⁻–N','NH4':'NH₄⁺–N','DIN':'DIN','TKN':'TKN','TN':'Total N','SRP':'SRP–P','TP':'TP–P'}
windows={'table_S1_16_day':('26 August–10 September 2021',16),
         'fire_period_69_day':('14 August–21 October 2021',69)}
for key,(period,days) in windows.items():
    source=OUT/(key+'_summary.csv')
    with source.open(encoding='utf-8-sig') as f:raw=list(csv.DictReader(f))
    values=[]
    for r in raw:
        rate=float(r['mean_rate_mg_m2_day']);mass=float(r['integrated_load_mg_m2'])
        tonnes=float(r['total_deposition_metric_tonnes'])
        concentration=float(r['added_concentration_13m_ug_L'])/1000
        assert math.isclose(rate*days,mass,rel_tol=1e-12)
        assert math.isclose(tonnes,mass*490e6/1e9,rel_tol=1e-12)
        assert math.isclose(concentration,mass/(13*1000),rel_tol=1e-12)
        values.append(dict(nutrient=r['nutrient'],element=r['element'],
            mean_rate_mg_m2_day=rate,mean_rate_kg_ha_day=rate*.01,
            maximum_interval_rate_mg_m2_day=float(r['max_overlapping_interval_rate_mg_m2_day']),
            total_deposition_metric_tonnes=tonnes,added_concentration_mg_L=concentration,
            cumulative_load_kg_ha=mass*.01,period=period,window_days=days,
            lake_area_km2=490,mixed_layer_depth_m=13,mixed_layer_volume_km3=6.37))
    with (OUT/('Table_S2_'+key+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(values[0]));w.writeheader();w.writerows(values)
    caption=f'Table S2. Midlake bulk atmospheric nutrient deposition during {period} ({days} days). Mean rates are weighted by collection duration. Total deposition assumes uniform loading across 490 km²; added concentrations assume complete retention and uniform mixing through 13 m (6.37 km³). Nitrogen constituents are expressed as N and phosphorus constituents as P.'
    table=[caption,'',
      '| Elements | Mean rate (mg m⁻² d⁻¹) | Mean rate (kg ha⁻¹ d⁻¹) | Maximum rate (mg m⁻² d⁻¹) | Total deposition (metric tonnes) | Added concentration (mg L⁻¹) |',
      '| --- | ---: | ---: | ---: | ---: | ---: |']
    for r in values:
        table.append(f"| {labels[r['nutrient']]} | {r['mean_rate_mg_m2_day']:.4f} | {r['mean_rate_kg_ha_day']:.6f} | {r['maximum_interval_rate_mg_m2_day']:.4f} | {r['total_deposition_metric_tonnes']:.3f} | {r['added_concentration_mg_L']:.6f} |")
    table+=['','Maximum rates are the largest collection-interval means among collections overlapping the stated window; individual-day maxima are unresolved. Bulk inputs include background deposition. DIN is included within total N; TKN includes NH₄–N. The daily-rate kg ha⁻¹ heading includes d⁻¹; cumulative kg ha⁻¹ loads are exported separately in the CSV.']
    (OUT/('Table_S2_'+key+'.txt')).write_text('\n'.join(table)+'\n',encoding='utf-8')
    print('Saved Table_S2_'+key+'.txt and .csv')
