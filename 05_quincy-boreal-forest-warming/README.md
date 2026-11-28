# Warming effects on growing season length, GPP and NPP in a boreal forest

*Course: Earth System Modelling (4th semester) · term paper*

A modelling study with the terrestrial biosphere model **QUINCY v1.0** (coupled C–N–P
cycles) at the SMEAR II site in Hyytiälä, Finland (FI-Hyy), a managed Scots pine
forest. The question: does warming that lengthens the growing season also increase
carbon gain?

📄 **Report:** [QUINCY_boreal_warming_report.pdf](QUINCY_boreal_warming_report.pdf)

## Experimental design

- Site-level QUINCY runs driven by the QUINCY FLUXNET forcing for FI-Hyy (1901–2014)
- 1000-year spin-up with recycled 1901–1930 meteorology, then transient runs
- Three scenarios: control, uniform +2 °C and +4 °C air temperature
- Growing season diagnosed from simulated GPP (15-day moving average, 10 % of the
  annual peak, five-day persistence criterion), since evergreen leaf phenology
  doesn't mark the season

## Key results (mean over 95 years)

| Scenario | Growing season (days) | Start (DOY) | End (DOY) | Seasonal GPP (gC m⁻²) | Seasonal NPP (gC m⁻²) |
|----------|------|------|-------|------|------|
| Control | 199.8 | 96.7 | 295.5 | 79.7 | 45.8 |
| +2 °C   | 215.3 | 86.1 | 300.4 | 82.1 | 45.2 |
| +4 °C   | 229.1 | 78.5 | 306.6 | 83.0 | 43.7 |

Warming of +4 °C lengthens the growing season by about 29 days, mostly through an
earlier start. GPP rises by 4 %, but higher autotrophic respiration lowers NPP by
about 5 %: a longer season does not mean more carbon for growth.

Model runs were performed on the university HPC cluster; run scripts are not included.
