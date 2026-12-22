# Kinase Inhibitor Hit Identification and Prioritization

## Project overview

This independent portfolio project applies R programming, exploratory data analysis, statistical methods and data visualization to a synthetic kinase inhibitor screening dataset within a parallel medicinal chemistry (PMC) framework.

The objective is to compare compound libraries, investigate relationships between potency and physicochemical properties, and identify compounds meeting multiple screening criteria.

The project combines my professional experience in medicinal chemistry and parallel library synthesis with the data analytics and statistical methods developed through my graduate studies in Health Data Analytics at McGill University.

## Data confidentiality

All data used in this project are synthetic and were generated for educational purposes. No employer, client or proprietary experimental data are included. The results do not represent an actual drug discovery campaign.

## Dataset

The dataset contains 1,000 fictional kinase inhibitor compounds distributed across five PMC libraries, with 200 compounds per library.

| Variable | Description |
|---|---|
| Compound_ID | Unique compound identifier |
| PMC_Library | Parallel medicinal chemistry library |
| IC50_nM | Biochemical potency (nM) |
| Solubility_uM | Aqueous solubility (µM) |
| LogD | Lipophilicity |
| TPSA_A2 | Topological polar surface area (Å²) |
| MW_g_mol | Molecular weight (g/mol) |

Missing measurements were intentionally included to simulate common data quality challenges encountered in screening datasets.

## Analytical workflow

1. Data import, quality assessment and missing-value evaluation
2. Potency classification and distribution analysis
3. Comparison of potency profiles across PMC libraries
4. Exploration of potency and physicochemical property relationships
5. Multi-parameter hit identification and prioritization
6. Descriptive statistics
7. Confidence intervals for prioritized hit rates
8. Chi-square test of independence
9. Pearson and Spearman correlation analysis
10. Multiple linear regression
11. Regression diagnostics and multicollinearity assessment
12. Sensitivity analysis of potency thresholds
13. Reproducible reporting using R Markdown

## Hit prioritization criteria

Compounds were prioritized using the following illustrative screening criteria:

| Parameter | Selection criterion |
|---|---|
| IC50 | <100 nM |
| Aqueous solubility | ≥10 µM |
| LogD | 1–3.5 |
| TPSA | ≤100 Å² |
| Molecular weight | ≤500 g/mol |

Compounds with missing measurements required for prioritization were excluded from the prioritized hit list.

These thresholds are illustrative and are not intended as universal medicinal chemistry selection criteria.

## Key findings

- Of the 1,000 compounds, 370 (37.0%) were classified as potent, 472 (47.2%) as moderately potent and 146 (14.6%) as weak. Potency measurements were missing for 12 compounds (1.2%).
- PMC-A demonstrated the strongest overall potency profile, while PMC-D contained fewer potent compounds.
- Potency alone was insufficient for compound prioritization when additional physicochemical properties were considered.
- The multiple linear regression model explained approximately 37.9% of the observed variability in log-transformed IC50.
- Sensitivity analysis evaluated how changes in potency thresholds affected compound selection.

## Selected visualizations

### Potency classification across PMC libraries

![Potency classification](figures/02_library_potency_classes.png)

### Potency versus aqueous solubility

![Potency and solubility](figures/03_potency_solubility.png)

### Confidence intervals for prioritized hit rates

![Hit rate confidence intervals](figures/06_hit_rate_confidence_intervals.png)

### Spearman correlation analysis

![Correlation heatmap](figures/07_spearman_correlation_heatmap.png)

## Applications in medicinal chemistry

This analytical workflow illustrates how statistical methods and data visualization can support:

- Comparison of parallel medicinal chemistry libraries
- Screening data quality assessment
- Identification of promising compounds for further evaluation
- Investigation of potency and physicochemical property trade-offs
- Data-driven compound prioritization
- Evaluation of screening threshold sensitivity

The workflow can be adapted to larger screening datasets and extended to incorporate additional experimental properties.

## Tools and skills

- R and RStudio
- dplyr
- ggplot2
- cowplot
- car
- R Markdown and knitr
- Exploratory data analysis
- Statistical inference
- Hypothesis testing
- Correlation and regression analysis
- Data visualization
- Reproducible scientific reporting

## Repository structure

| File or folder | Description |
|---|---|
| `data/` | Synthetic screening dataset |
| `analysis.R` | Complete analytical workflow |
| `analysis.Rmd` | Reproducible analytical report |
| `analysis.html` | Generated HTML report |
| `figures/` | Nine analytical figures |
| `results/` | Exported statistical results and prioritized compounds |
| `kinase-inhibitor-pmc-portfolio.Rproj` | RStudio project file |
| `README.md` | Project documentation |

## Reproducing the analysis

1. Download or clone this repository.
2. Open `kinase-inhibitor-pmc-portfolio.Rproj` in RStudio.
3. Install the required packages:

```r
install.packages(c(
  "ggplot2",
  "dplyr",
  "cowplot",
  "ggpubr",
  "car",
  "knitr",
  "rmarkdown"
))
```

4. Open `analysis.R` and click **Source**.
5. Open `analysis.Rmd` and click **Knit** to generate the HTML report.
6. Review the generated figures and CSV results.

## Limitations

- The dataset is synthetic and does not represent experimental screening results.
- Structural information, selectivity, ADME, pharmacokinetic and confirmatory assay data are not included.
- Screening thresholds are illustrative rather than experimentally validated.
- The regression model is exploratory and has not been independently validated for prediction.
- Statistical associations should not be interpreted as causal relationships.

## Future development

The next stage of this portfolio will explore an interactive R Shiny dashboard for PMC library comparison, compound filtering and multi-parameter hit prioritization.

## Author

**Tabinda Ahmad**

Senior Research Associate — Medicinal Chemistry and Parallel Medicinal Chemistry

Graduate studies in Health Data Analytics, McGill University