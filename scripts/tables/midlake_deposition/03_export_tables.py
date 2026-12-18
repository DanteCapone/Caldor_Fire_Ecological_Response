"""Export the midlake deposition tables for both study windows."""
import csv
import math
from pathlib import Path

import os
import subprocess
import sys

folder = Path(__file__).parent
subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "--vanilla",
                str(folder / "01_read_collection_dates.R")], check=True)
subprocess.run([sys.executable, str(folder / "02_calculate_loads.py")], check=True)
OUT = Path("midlake_mg_rates")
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
