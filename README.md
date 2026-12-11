# Petrophysical Well Log Evaluation & Water Saturation Pipeline

## Overview
Automated Python workflow for parsing industry-standard `.las` well log data, isolating clean sandstone intervals, and estimating continuous water and hydrocarbon saturations using Archie's equation.

## Methodology
1. **Data Ingestion:** Parsed Gamma Ray, Bulk Density, Neutron Porosity, and Deep Resistivity logs using `lasio` and `pandas`.
2. **Shale Filtering:** Computed linear Shale Volume ($V_{sh}$) from Gamma Ray logs to isolate clean sand reservoirs ($V_{sh} < 0.30$).
3. **Pickett Plot & Archie's Equation:** Constructed a log-log Pickett Plot to validate $a$, $m$, and $R_w$, and computed continuous $S_w$ and hydrocarbon saturation ($1 - S_w$).

## Results
![Pickett Plot](pickett_plot.png)
![Well Log Evaluation](well_log_evaluation.png)
