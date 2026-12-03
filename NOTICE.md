# Reuse and attribution

## Analysis code

The reference analysis follows the idopNetwork framework. [estimator_functions.R](computational/scripts/estimator_functions.R) contains the project's routines for dependency selection and animal-level cross-validation. The R packages are installed separately. In the reference environment, idopNetwork 0.1.2 is GPL (version 3 or later), glmnet 4.1-10 is listed as GPL-2 and jsonlite 2.0.0 is MIT. See the [idopNetwork](https://cran.r-project.org/package=idopNetwork), [glmnet](https://cran.r-project.org/package=glmnet) and [jsonlite](https://cran.r-project.org/package=jsonlite) package records.

[em_repaired.R](computational/scripts/em_repaired.R) retains the GPL-3.0-or-later terms of the historical R reference implementation, as indicated by its SPDX header. The full GPL text is in [LICENSES/GPL-3.0.txt](LICENSES/GPL-3.0.txt). The rights in other author-supplied materials remain with their respective holders unless a separate license is identified.

## Measurements and derived analysis inputs

The response matrix adapts Supplementary Data 2 of Ding et al. (2021), `41467_2021_26310_MOESM5_ESM.xlsx`, sheet `Table S2`. The adaptation selects 610 regional samples, assigns project feature identifiers and exports processed peak heights to CSV. The SHA-256 for the archived publisher workbook is `e2b24fe1bf0bd4c24b3fabadb5c6b51909be420e5f41cb6bac9fda804a99ce38`. The source publication is under CC BY 4.0, subject to any separate credit notices. The Metabolomics Workbench deposit PR001047 is cited independently. [Ding et al.](https://doi.org/10.1038/s41467-021-26310-y) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [PR001047](https://doi.org/10.21228/M8C68D)

## Reference annotations

The tables for Supplementary Figures S7–S8 are supplied with the manuscript in `Supplementary_Data.zip`. The KEGG counts are keyed by pathway ID. Pathway names and compound-to-pathway links came from archived outputs of `list/pathway` and `link/pathway/compound` dated 28 October 2026. KEGG is copyright Kanehisa Laboratories. Retrieve names and source records from KEGG under its terms. [KEGG API](https://www.kegg.jp/kegg/rest/keggapi.html) · [KEGG terms](https://www.kegg.jp/kegg/legal.html)

The CSF counts use terms derived from abnormal human CSF concentration records in the CSF Metabolome Database All CSF Metabolites XML release of 24 October 2021 (version 5.0). The provider requires explicit permission and acknowledgment for use or redistribution of its data for commercial purposes. [CSF terms and downloads](https://www.csfmetabolome.ca/downloads) · [Wishart et al.](https://doi.org/10.1016/j.jchromb.2008.05.001)

The accompanying feature mapping records the resolved identifiers and decisions used in the analysis. The upstream database files are available from the providers under their respective terms.
