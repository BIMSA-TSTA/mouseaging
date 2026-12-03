# Mouseaging

Mouseaging is the computational companion to a study of regional metabolic networks in the aging mouse brain. It combines idopNetwork fits with GLMY path homology to identify which brain-region sets and fitted-network subsets realize a reference class, and which network edits recover those realizations.

## Quick start

From the repository root, run with Python 3.10 or later:

```sh
python computational/scripts/reproduce.py verify
python computational/scripts/reproduce.py interpret
python computational/scripts/check_cases.py
```

These commands check the processed inputs and 854 stored source graphs, interpret a known-answer directed-graph example, and verify the C12 lifetimes, 482 matched graphs, 218 regional intersections, and four class-registration entries.

The repository includes the complete processed response matrix. If you are working from the split response files supplied with the manuscript, use the assembly instructions in the supplementary software package to restore that matrix.

## Refit a source graph

The reference environment used R 4.5.3, glmnet 4.1-10 and jsonlite 2.0.0. With R packages available to `Rscript --vanilla`, run:

```sh
python computational/scripts/reproduce.py refit
```

This command refits one 16-week C08 source graph with animal `EA_F8` omitted and compares its edge set with the saved fit. Use digest 0.6.39 for allocation refits and [requirements.txt](requirements.txt) for molecular resampling. The estimation settings and stored inputs provide the seeds and folds.

## Code and data

| Location | Contents |
| --- | --- |
| [Computational scripts](computational/scripts/) | Network fitting, graph checks and case analyses |
| [Source and region toolkit](analysis_materials/source_region_toolkit/) | Standalone GLMY interpreter and examples with expected outputs |
| [Evidence index](Evidence_index.csv) | Paper and Supplement results mapped to scripts, inputs and saved outputs |
| [Data index](computational/DATA_INDEX.csv) and [data dictionary](computational/DATA_DICTIONARY.csv) | Distributed input files, checksums and field definitions |

Some saved result files also record checksums for archival intermediate inputs. The data index identifies files supplied in this repository. The study counts, module coverage and resolved compound mappings used for Supplementary Figures S7–S8 are supplied separately with the manuscript's supplementary data.

The processed peak heights come from Supplementary Data 2, Table S2, of [Ding et al. (2021)](https://doi.org/10.1038/s41467-021-26310-y). The associated dataset is [Metabolomics Workbench PR001047](https://doi.org/10.21228/M8C68D). The study includes 1,547 features across ten regions in 61 mice.

See [CITATION.md](CITATION.md) for citation guidance and [NOTICE.md](NOTICE.md) for component-specific attribution and reuse terms.
