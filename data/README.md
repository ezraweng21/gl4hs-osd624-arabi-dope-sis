# Analysis inputs

Run `python scripts/download_osd624.py` from the repository root. The script downloads two files from NASA's [OSD-624 file catalog](https://osdr.nasa.gov/osdr/data/osd/files/624).

| NASA source file | Local input |
| --- | --- |
| `GLDS-611_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv` | `data/OSD-624_counts.csv` |
| `s_OSD-624.txt`, inside `OSD-624_metadata_OSD-624-ISA.zip` | `data/metadata/s_OSD-624.txt` |

NASA's file catalog lists the STAR count matrix under its original `GLDS-611` filename. The OSD-624 study page and DOI identify the dataset used here.

`mygene_annotations.json` is the saved [MyGene.info](https://mygene.info/) query response for the variance-filtered *Arabidopsis thaliana* genes. The enrichment scripts use its Gene Ontology biological-process annotations so the calculation uses the same annotation snapshot. See the [Gene Ontology Consortium's citation and license information](https://geneontology.org/page/use-and-license).

The gene-family test uses the HSF list from [PlantGSEA's TAIR-derived Arabidopsis family data](https://bioinformatics.cau.edu.cn/PlantGSEA/database/Ara_GFam) and the HSP20 list from [Waters et al. (2008)](https://doi.org/10.1007/s12192-008-0023-7), cross-checked against [Waters (2020)](https://doi.org/10.1111/nph.16536).
