# Divergent Heat Shock Responses During Suborbital Spaceflight

How does *Arabidopsis thaliana* respond during the first minutes of suborbital flight? Team Arabi-dope!-sis (OSD-624-3) reanalyzed RNA sequencing data from Virgin Galactic's Unity 22 flight for the **2026 NASA GeneLab for High Schools (GL4HS) Capstone**. Small heat shock protein genes showed larger expression changes than heat shock factor genes across all seven comparisons. The team used that pattern to propose experiments on how plants recover from repeated stress during spaceflight.

## Capstone and ASGSR 2026

After presenting at the GL4HS Capstone Showcase, Arabi-dope!-sis was selected as one of three winning teams in the capstone proposal competition. NASA funded conference registration, airfare, and lodging through a travel stipend administered by ASGSR. The team presented **poster 119** on December 5, 2026, in the High School/Middle School Student Poster Session at the **42nd Annual Meeting of the American Society for Gravitational and Space Research** in Crystal City, Virginia.

| Material | What it covers |
| --- | --- |
| [Capstone showcase slides](docs/capstone-showcase-slides.pdf) | The team's research question, analysis, and proposed experiments |
| [ASGSR 2026 conference abstract](docs/asgsr-2026-abstract.md) | The abstract prepared for the student poster session |
| [ASGSR 2026 poster](docs/asgsr-2026-poster.pdf) | The final poster with figures, results, limitations, and follow-up experiments |

[NASA GeneLab for High Schools](https://www.nasa.gov/ames/genelab-for-high-schools/) · [ASGSR 2026 Annual Meeting](https://asgsr.org/2026-crystal-city-va/)

## Research question

Plants grown on long missions may encounter repeated stress, starting with launch. Heat shock factors (HSFs) help regulate molecular chaperones, including small heat shock proteins (HSP20s), that protect other proteins during stress. The team asked whether the transcriptional responses of these two gene families moved together during the brief transitions of suborbital flight and whether the observed pattern could motivate a test of sustained heat tolerance.

## Data and analysis

NASA's Open Science Data Repository study **OSD-624** contains bulk RNA-seq from leaves and roots of seven-day-old *Arabidopsis thaliana* Col-0 seedlings. Samples were fixed during carrier aircraft climb, at the start of microgravity, or at the end of microgravity. The analysis used 36 samples, with three flight and three ground samples for each tissue and phase combination. The replicates within each group shared a fixation tube.

1. Inspect sample metadata and expression structure using PCA.
2. Fit one pooled and six tissue-by-phase flight-versus-ground contrasts using PyDESeq2.
3. Run Gene Ontology biological-process over-representation analysis and preranked gene set enrichment analysis.
4. Compare the HSF and HSP20 fold-change distributions with two-sided Wilcoxon rank-sum tests and adjust across the seven contrasts. Use a count-only filter for this family comparison to retain genes with small changes, then check the pattern in the variance-filtered run.

[NASA OSDR dataset](https://osdr.nasa.gov/bio/repo/data/studies/OSD-624) · [Dataset DOI](https://doi.org/10.26030/8ane-wq52) · [Original study by Ferl et al.](https://doi.org/10.1038/s41526-023-00340-w)

## Findings

- The variance-filtered pooled comparison identified **65 upregulated and 43 downregulated genes** in flight, using a Benjamini–Hochberg adjusted *p* < 0.05 and an absolute log₂ fold change > 1.
- HSP20 genes had higher flight-versus-ground fold-change ranks than HSF genes in **all seven contrasts** (adjusted *p* from 3.05 × 10⁻⁵ to 2.12 × 10⁻³). In the pooled contrast, median log₂ fold changes were **+2.25 for HSP20s** and **−0.08 for HSFs**. Several individual heat-inducible HSFs, including *HsfA2*, *HsfA7a*, and *HsfB2b*, were lower in flight in the pooled comparison.
- HSP20 induction was already visible before rocket boost. The data measure transcript abundance, and HSF activity is also regulated at the protein level. The cause of the response and its effect on tolerance to a later heat stress remain open questions.

![Distributions of HSF and HSP20 log2 fold changes across seven flight-versus-ground comparisons](figures/heat-shock-families.png)

*Points are individual genes, and horizontal markers show family medians. Read the [rank-sum summary](results/heat-shock-family-rank-sum.csv), [gene-level results](results/heat-shock-family-gene-results.csv), and [differential-expression counts](results/differential-expression-summary.csv).*

## Run the analysis

Use Python 3.12. From the repository root, create and activate a virtual environment, then run:

```sh
python -m pip install -r requirements.txt
python scripts/download_osd624.py
python scripts/differential_expression.py
python scripts/preranked_gsea.py
python scripts/heat_shock_family_test.py
```

The download script retrieves the public STAR count matrix and ISA sample metadata from NASA. The analysis writes tables and figures to `outputs/`. The tracked `results/` and `figures/` contain selected results from the capstone. See the [data notes](data/README.md) for the input files and the Gene Ontology annotation snapshot.

The [results notebook](notebooks/osd624-results.ipynb) walks through the saved differential-expression and gene-family results. It runs with the bundled CSV files and pandas.

## Team and acknowledgments

I worked with Chloe Xu, Agasya Mukkapati, and Huanran Yu on **Arabi-dope!-sis**. I contributed to the RNA-seq analysis and co-presented our poster at ASGSR. The poster credits all four of us as equal contributors.

I thank my teammates for their collaboration, Dr. Ben Sikes and Ms. Rachel Rivero for their guidance, and NASA GeneLab for High Schools for supporting our project. I also thank Samrawit Gebre, Jennifer Claudio, James Casaletto, and Elizabeth Blaber, who are credited on our ASGSR poster.
