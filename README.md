# Predicting unplanned ICU transfer in hospitalised children

An exploratory bibliometric and science mapping analysis of publications on machine learning for predicting unplanned transfer from paediatric wards to intensive care. The unit of analysis is a publication. This repository contains bibliographic records and R analyses, with no patient-level prediction model.

[OSF registration](https://doi.org/10.17605/OSF.IO/KFDE5) · [Zenodo archive](https://doi.org/10.5281/zenodo.25827200) · [Search strategies](InputFiles/Search%20Strings.txt)

## Reproduce the analysis

Download or clone the full repository. Open RStudio in the repository root and run the following in a fresh R session. Use a separate output directory to preserve the archived results.

```r
stopifnot(dir.exists("InputFiles"))
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
Sys.setenv(
  PICU_INPUT = normalizePath("InputFiles"),
  PICU_OUTPUT = file.path(getwd(), "Reproduced")
)
source("PICU_Bibliometric_Ananlysis.R")
```

The script uses Windows paths by default. Set both variables before sourcing it. Keep the original input names and contents unchanged. The script checks the exports and uses record-specific screening decisions and a fixed OpenAlex citation snapshot. A new search requires updating those decisions and citation data.

## Read the results

| File | Contents |
| --- | --- |
| [Report](OutputFiles/PICU_Report.html) | Download and open locally for the analysis summary and limitations |
| [Screening log](OutputFiles/PICU_Screening.csv) | Record-level decisions, reasons and analysis groups |
| [Tables](OutputFiles/PICU_Tables.xlsx) | Publication details and summary tables |
| [Figures](OutputFiles/PICU_Figures.pdf) | Plots from the analysis |
| [R objects](OutputFiles/PICU_Analysis.rds) | Saved objects for inspection with `readRDS()` |
| [Session](OutputFiles/PICU_Session.txt) | R and package environment for the archived run |

## Interpret the snapshot

The exports contain 450 records from PubMed (119), OpenAlex (54) and CENTRAL (277). The Cochrane search displayed 280 hits. The reason for the three-record difference is unresolved. After removing 31 DOI duplicates, 419 records entered computer-assisted screening.

The primary set contains seven publications. The expanded sensitivity set includes those seven plus six additional publications. Three primary papers report transfer separately, one requires associated critical deterioration and three include transfer in a composite outcome. Interpret network patterns descriptively given the small sample.

The OSF registration was retrospective. Searching, preliminary selection and initial analyses preceded registration. The archived outputs document that analysis stage. Cite the registration for the protocol and the corresponding archived version for the code and results.
