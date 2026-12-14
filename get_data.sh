#!/usr/bin/env bash
# Download the CDC datasets used in analysis.py into data/
set -euo pipefail
mkdir -p data && cd data
BASE=https://data.cdc.gov/resource
YEARS="year%20in('2018','2019','2020','2021','2022')"
# County-year mean of daily population-weighted PM2.5 (EPA Downscaler)
curl -sS -o pm25_annual.json "$BASE/53mz-4zqd.json?\$select=year,statefips,countyfips,avg(pm25_pop_pred)%20as%20mean_pm,count(*)%20as%20ndays&\$where=$YEARS&\$group=year,statefips,countyfips&\$limit=50000"
# Days per county-year with daily PM2.5 above 35 ug/m3
curl -sS -o pm25_bad.json "$BASE/53mz-4zqd.json?\$select=year,statefips,countyfips,count(*)%20as%20baddays&\$where=$YEARS%20AND%20pm25_pop_pred%20%3E%2035&\$group=year,statefips,countyfips&\$limit=50000"
# CDC PLACES county prevalence: asthma, COPD, smoking, obesity (age-adjusted)
curl -sS -o places.csv "$BASE/swc5-untb.csv?\$where=measureid%20in('CASTHMA','CSMOKING','COPD','OBESITY')%20AND%20datavaluetypeid='AgeAdjPrv'&\$limit=50000"
echo "Downloaded: $(ls)"
