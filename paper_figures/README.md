# Figures and tables

- **`make_paper_figures.ipynb`**: the executed notebook behind every data panel of the manuscript,
  Supplementary Table S3 and the data-derived numbers of the text. It writes png, pdf and svg panels
  and the table to `figures/`, and prints each number next to a label naming the claim, beside the
  panel it belongs to or in a section named after its part of the manuscript. Its jupytext `.py`
  source is kept locally. Fig. 1, Fig. 2h and Supplementary Fig. S1 are schematics and are not made
  here.
- **`_figure_style/`**: the shared matplotlib style and fonts.

Panels made by the notebook:

| Panel | Content |
|---|---|
| Fig. 2a | Time to read 50 random donors, cellink and seven other libraries |
| Fig. 2b | Peak memory, in memory vs. chunked, against variants and donors |
| Fig. 2c | Top-variant PIP vs. credible-set size, all credible sets |
| Fig. 2d | Precision-recall, scooby vs. track-matched Borzoi, TraitGym-matched controls |
| Fig. 2e | XCL2 credible set of rs77045810: flat vs. scooby- and Borzoi-informed SuSiE PIP |
| Fig. 2f | rs61801331 cis effect on XCL1 and XCL2 by cell type |
| Fig. 2g | Genome-wide colocalization, top ten traits, stacked by cell type |
| Fig. 2i | HEOCA combined enrichment for IBD, Crohn's disease and NAFLD |
| Supp. Fig. S2a | Donors passing quality control per cell type, four cohorts |
| Supp. Fig. S2b | scooby vs. track-matched Borzoi correlation per cell type |
| Supp. Fig. S3a-c | XCL2 eGene discovery, scooby vs. null control, top-variant PIP per cell type, marked where scooby's pick has the top PIP |
| Supp. Fig. S3d | Trans rank of ZFP41 for rs61801331 |
| Supp. Fig. S3e-f | Predicted profiles of the rs77045810 credible set, raw and cumulative |
| Supp. Fig. S3g | XCL2 credible set of rs145612363: flat vs. informed SuSiE PIP |
| Supp. Fig. S3h | rs77045810 and rs145612363, marginal vs. conditional effects |
| Supp. Fig. S3i | rs61801331 effect from all reads vs. reads covering no common variant |
| Supp. Table S3 | Software benchmark, median (IQR) per access pattern |

Number sections without a panel of their own:

| Section | Numbers |
|---|---|
| Results and Methods: cohorts and eQTL discovery | Donors, cells and cell types per cohort; eGenes; cell types tested |
| Methods: sequence-model scoring | scooby fine-tuning donors, pools and cells |
| Methods: positives and controls (with Fig. 2d) | TraitGym-matched positives, exclusions and controls |
| Methods: genome-wide colocalization scan (with Fig. 2g) | Traits, gene-cell type pairs, GWAS sample sizes |
| Results and Methods: HEOCA cells (with Fig. 2i) | NOD2, IRGM, LRRK2 and marker detection in hematopoietic and Paneth cells |
| Methods: fine-mapping LD and selection of XCL2 | LD between the three lead variants; selection rank; tau |
| Supplementary Note 1 | Benchmark fold differences, trial ranges, conversion time |
| Supplementary Note 2 | Conditional tests and the read-level control of rs61801331 |
| Supplementary Table S5 | cellink preparation lines per call, calls, entry points and their union |

Inputs come from `data/` (also reached through the `results` and `logs` links).
