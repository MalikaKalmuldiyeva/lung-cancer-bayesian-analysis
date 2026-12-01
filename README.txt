README: reproducing the group analysis
======================================

Project: Bayesian analysis of smoking history, age and histological subtype in non-small cell
lung cancer (cBioPortal, nsclc_tcga_broad_2016, 1144 patients).
Group: Group02 (group 2).

How to run
----------
1. Install R (written and tested with R 4.6.1). Only base R is used, no extra packages.
2. All code is in one file, Group02_Analysis.R: Part 1 (Malika), Part 2 (Miras), Part 3 (Raibek),
   Part 4 (Zhanibek), Part 5 (Bereket), in that order, each under a banner with its author.
3. Run:   Rscript Group02_Analysis.R
   An internet connection is needed once: Part 1 downloads the two clinical tables from
   media.githubusercontent.com/media/cBioPortal/datahub/master/public/nsclc_tcga_broad_2016/.
   Run time: 8 to 22 seconds in repeated runs (R 4.6.1, Windows 11); depends on the download.
4. Everything is written to results/. Random seeds are set inside each part, so a rerun gives
   identical numbers. results/Part5_results/numbers_check.csv compares 17 numbers reported by
   the group with the numbers reproduced in the same run; all 17 match.

Files
-----
Group02_Analysis.R                  all code, five parts in one file:
                                    Part 1 data loading, cleaning, descriptive tables and figures
                                    Part 2 RQ1 smoking history and subtype, Beta-Binomial
                                    Part 3 RQ2 age and subtype, Normal-Normal
                                    Part 4 prior sensitivity for RQ1 and RQ2
                                    Part 5 posterior predictive checks, numbers check
Group02_Presentation.pdf            group slides (15 slides)
StudentID_Teamwork_Comments.pdf     the submitting student's own confidential teamwork comments
results/                            all tables and figures (including Rplots.pdf from Part 1);
                                    sessionInfo.txt lists the R setup
data/rq1_smoking_data.csv           analysis table for RQ1 (1087 patients), as written by Part 1
data/rq2_age_data.csv               analysis table for RQ2 (955 patients), as written by Part 1
Part 3 uses objects created by Part 1, so the parts run in one R session, in this order.
The two files in data/ are copies of what Part 1 writes, kept so the analysis tables can be inspected
without downloading. The code does not read data/; it downloads the cBioPortal source tables itself and
rewrites these files in results/. Columns: PATIENT_ID (public TCGA id), AGE, SMOKING_HISTORY,
CANCER_TYPE_DETAILED, SMOKING_GROUP, SUBTYPE, SQUAMOUS. No names or contact data.
Redistribution: the data are public cBioPortal/TCGA tables; the terms of use were checked by
Bereket Kartbayev.

Who wrote what (shared code, roles acknowledged)
------------------------------------------------
Part 1: Malika.  Part 2: Miras.  Part 3: Raibek.  Part 4: Zhanibek.  Part 5: Bereket.
The code of Parts 1-4 is included unchanged from the versions their authors supplied; the five
parts were joined into one file with only an author banner before each part and a short setup
block at the top (results folder, and a no-op View() because Part 1 calls View()).
Part 2 is Miras's updated version of 2026-11-30: same model and numbers, two extra figures
(results/RQ1_results/group_posteriors.png, posterior_contrasts.png).
Part 4 history: an initial draft was prepared by Bereket; Zhanibek then revised it (input checks,
corrected method label, grid stability check, extra figures, as well as RQ1 verification and report
drafting). The revised script was run by Bereket on 2026-11-26 in R 4.6.1 on the group's data
(exit code 0, grid check Stable = TRUE, numbers identical to the initial draft).
Part 5, the joining of the parts into one file, and the slide deck were prepared by Bereket
(including R code debugging, verification of the reasoning, and slide layout).
Runs: on 2026-11-30 Group02_Analysis.R was run from an empty folder on Bereket's computer (R 4.6.1,
Windows 11): exit code 0, no warnings, 17 of 17 numbers reproduced, all result files identical to
the previous verified run. Zhanibek reported the same 17 of 17 on 2026-11-30 (R 4.6.2, Posit Cloud).