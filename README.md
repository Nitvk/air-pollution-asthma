# Air pollution and asthma across U.S. counties

**Author:** Nithilan Vinoth Kumar · December 2026

Does dirtier air mean more adults living with asthma? This project links five years of daily fine-particle
pollution (PM2.5) for every U.S. county to CDC estimates of adult asthma, and tests the link with
correlations, quintile comparisons and regression adjusted for smoking and obesity.

📄 **Full paper:** [paper.pdf](paper.pdf)

## Key findings

- Across **2,865 counties** (45 states + DC, 311 million people), mean PM2.5 and adult asthma prevalence were
  essentially unrelated (Pearson r = −0.05; Spearman ρ = −0.002).
- **Smoking** was by far the strongest predictor of county asthma rates (r = 0.53).
- **Within states**, each additional high-pollution day per year (daily PM2.5 > 35 µg/m³) was linked to
  +0.016 percentage points of asthma (95% CI 0.003–0.029, p = 0.017). This held in population-weighted models
  (p < 0.001).
- High-pollution days were concentrated in the 2020–2021 wildfire years (74% of the 2018–2022 total).

![Asthma by PM2.5 quintile](output/fig2_quintiles.png)

## Data

| Dataset | Source | Years |
| --- | --- | --- |
| [Daily County-Level PM2.5 Concentrations](https://data.cdc.gov/d/53mz-4zqd) | EPA Downscaler model, via CDC Environmental Public Health Tracking Network | 2018–2022 |
| [PLACES: County Data](https://data.cdc.gov/d/swc5-untb) | CDC, from BRFSS (age-adjusted prevalence of asthma, COPD, smoking, obesity) | 2023 survey |

The daily PM2.5 series (about 25 million rows) is aggregated on the CDC server to county-year means and counts of
days above 35 µg/m³. `get_data.sh` re-downloads everything into `data/`; copies are included for reproducibility.

## Reproduce

```bash
./get_data.sh                      # optional: re-download the data
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python analysis.py       # writes output/ (results.json, CSVs, figures)
```

## Repository layout

| Path | Contents |
| --- | --- |
| `analysis.py` | Merge, correlations, quintiles, OLS and population-weighted (WLS) regressions, figures |
| `get_data.sh` | Downloads the two CDC datasets |
| `data/` | Raw downloaded data |
| `output/` | Merged county table, model results, figures |
| `paper.pdf` | The research paper |

## Limitations

County asthma estimates in PLACES are model-based, county averages cannot show individual exposure (ecological
fallacy), and no national public dataset gives daily asthma visits by county, so short-term "spike" effects are
tested only indirectly. See the paper for details.
