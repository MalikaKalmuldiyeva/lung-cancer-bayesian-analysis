# Bayesian Analysis of Lung Cancer Subtypes

Our SDS 207 Bayesian Statistics team used R to study two questions in a cohort of patients with non-small cell lung cancer. How did the share of squamous cell carcinoma vary with smoking history? How did mean age at diagnosis differ between squamous cell carcinoma and adenocarcinoma?

## Data and approach

We merged clinical tables from the TCGA Broad 2016 cohort on cBioPortal. The merged dataset contains **1,144 patients**, with one row per patient. Separate analysis samples included **1,087 patients** with known smoking history and **955 patients** with a recorded age.

We used Beta–Binomial models for subtype proportions and a Normal–Normal model for the age comparison. We examined sensitivity to alternative priors and used posterior predictive checks to assess model fit.

## Findings

| Comparison | Posterior mean difference | 95% credible interval |
| --- | ---: | ---: |
| Squamous share, current vs. never smokers | 30.14 percentage points | 20.84 to 38.91 percentage points |
| Mean age at diagnosis, squamous vs. adenocarcinoma | 1.79 years | 0.61 to 2.97 years |

The smoking comparison describes subtype shares among patients already diagnosed with lung cancer. Age was missing more often for adenocarcinoma patients, which may affect the age comparison.

## My contribution

I formulated the research questions, merged the clinical tables by patient ID, recoded smoking history, checked missingness by subtype, prepared the two analysis samples, and helped with the presentation.

## Explore the project

- [R analysis script](Group02_Analysis.R) and [team presentation](Group02_Presentation.pdf)
- Prepared inputs for the [smoking analysis](rq1_smoking_data.csv) and [age analysis](rq2_age_data.csv)
- [Original project notes](README.txt)
