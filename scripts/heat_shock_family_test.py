from pathlib import Path
import json
import math
import shutil
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from openpyxl import load_workbook
from scipy.stats import mannwhitneyu, rankdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


warnings.filterwarnings("ignore", category=FutureWarning)

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data"
SAVED = ROOT / "outputs" / "analysis"
OUT = ROOT / "outputs" / "family-test"
PRIMARY_DE = OUT / "primary_deseq_total_count_filter"
SAVED_FILES = OUT / "module2_saved_files"
for folder in (OUT, PRIMARY_DE, SAVED_FILES):
    folder.mkdir(parents=True, exist_ok=True)


# The HSF record is copied from the downloadable PlantGSEA Arabidopsis gene-family
# dataset, whose record identifies its source as "TAIR Gene Family".
HSF_SOURCE_URL = "https://bioinformatics.cau.edu.cn/PlantGSEA/database/Ara_GFam"
HSF_SOURCE_RECORD = (
    "HSF_TRANSCRIPTION_FACTOR_FAMILY\tHSF Transcription Factor Family\t"
    "AT4G13980,AT5G16820,AT5G62020,AT5G45710,AT4G11660,AT4G18880,"
    "AT4G17750,AT3G24520,AT4G36990,AT1G32330,AT5G03720,AT1G67970,"
    "AT3G63350,AT5G43840,AT3G22830,AT1G46264,AT2G26150,AT2G41690,"
    "AT3G02990,AT3G51910,AT5G54070"
)
HSF_GENES = HSF_SOURCE_RECORD.split("\t")[2].split(",")

# The downloadable TAIR-family collection does not contain an HSP20 record.
# The complete 19-member TAIR-ID list is taken from Table 1 of Waters et al.
# (2008), doi:10.1007/s12192-008-0023-7, and cross-checked against the complete
# list printed by Waters (2020), doi:10.1111/nph.16536.
HSP20_SOURCE_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC2673885/"
HSP20_CROSSCHECK_URL = "https://doi.org/10.1111/nph.16536"
HSP20_GENES = [
    "AT3G46230", "AT1G59860", "AT2G29500", "AT1G53540", "AT1G07400",
    "AT5G59720", "AT5G12020", "AT5G12030", "AT1G54050", "AT4G21870",
    "AT5G54660", "AT2G19310", "AT5G37670", "AT5G47600", "AT4G10250",
    "AT4G27670", "AT5G51440", "AT4G25200", "AT1G52560",
]

assert len(HSF_GENES) == 21 and len(set(HSF_GENES)) == 21
assert len(HSP20_GENES) == 19 and len(set(HSP20_GENES)) == 19

(OUT / "Ara_GFam_TAIR_family_source.tsv").write_text(
    "gene_set_id\tdescription\tgene_ids\tdataset_url\n"
    + HSF_SOURCE_RECORD
    + f"\t{HSF_SOURCE_URL}\n",
    encoding="utf-8",
)


counts_raw = pd.read_csv(SOURCE / "OSD-624_counts.csv")
metadata = pd.read_csv(SOURCE / "metadata" / "s_OSD-624.txt", sep="\t")
gene_column = counts_raw.columns[0]
counts_raw[gene_column] = counts_raw[gene_column].astype(str).str.upper()
sample_names = [
    column
    for column in counts_raw.columns[1:]
    if column in set(metadata["Sample Name"])
]
counts = counts_raw.set_index(gene_column)[sample_names].T.astype(int)
metadata = metadata.set_index("Sample Name").loc[sample_names].copy()
metadata["condition"] = metadata["Factor Value[Altered Gravity]"].map(
    {"Suborbital Flight": "Flight", "Ground Control": "Ground"}
)
metadata["tissue"] = metadata["Factor Value[Organism Part]"].map(
    {"Plant Roots": "Roots", "Plant Leaves": "Leaves"}
)
metadata["phase"] = (
    metadata["Factor Value[Time]"]
    .str.extract(r"([123])", expand=False)
    .map({"1": "P1", "2": "P2", "3": "P3"})
)

gene_totals = counts.sum(axis=0)
counts_total50 = counts.loc[:, gene_totals >= 50]

comparison_samples = {"global": list(metadata.index)}
for tissue in ("Leaves", "Roots"):
    for phase in ("P1", "P2", "P3"):
        key = f"{tissue.lower()}_{phase.lower()}"
        comparison_samples[key] = metadata.index[
            (metadata["tissue"] == tissue) & (metadata["phase"] == phase)
        ].tolist()

comparison_order = [
    "global",
    "leaves_p1", "leaves_p2", "leaves_p3",
    "roots_p1", "roots_p2", "roots_p3",
]


def bh_adjust(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    m = len(ranked)
    adjusted = np.minimum.accumulate(
        (ranked * m / np.arange(1, m + 1))[::-1]
    )[::-1]
    restored = np.empty(m, dtype=float)
    restored[order] = np.minimum(adjusted, 1.0)
    return restored


def run_primary_deseq(comparison, selected_samples):
    cached_path = PRIMARY_DE / f"all_gene_results_{comparison}.csv"
    if cached_path.exists():
        print(f"USING CACHED {comparison}", flush=True)
        return pd.read_csv(cached_path)
    contrast_counts = counts_total50.loc[selected_samples].copy()
    contrast_counts = contrast_counts.loc[:, contrast_counts.sum(axis=0) >= 10]
    contrast_metadata = metadata.loc[selected_samples, ["condition"]].copy()
    contrast_metadata["condition"] = pd.Categorical(
        contrast_metadata["condition"], categories=["Ground", "Flight"]
    )
    print(
        f"RUNNING {comparison}: {contrast_counts.shape[0]} samples, "
        f"{contrast_counts.shape[1]} genes",
        flush=True,
    )
    dataset = DeseqDataSet(
        counts=contrast_counts,
        metadata=contrast_metadata,
        design="~condition",
        refit_cooks=True,
        n_cpus=4,
        quiet=True,
    )
    dataset.deseq2()
    stats = DeseqStats(
        dataset,
        contrast=["condition", "Flight", "Ground"],
        n_cpus=4,
        quiet=True,
    )
    stats.summary()
    results = stats.results_df.copy()
    results.index.name = "gene_id"
    results = results.reset_index()
    results["comparison"] = comparison
    results.to_csv(PRIMARY_DE / f"all_gene_results_{comparison}.csv", index=False)
    print(f"COMPLETED {comparison}", flush=True)
    return results


primary_results = {
    comparison: run_primary_deseq(comparison, comparison_samples[comparison])
    for comparison in comparison_order
}


family_rows = []
for family, genes, source, citation in [
    (
        "HSF",
        HSF_GENES,
        HSF_SOURCE_URL,
        "PlantGSEA Ara_GFam record sourced from TAIR Gene Family",
    ),
    (
        "HSP20",
        HSP20_GENES,
        HSP20_SOURCE_URL,
        "Waters et al. 2008 Table 1; cross-check Waters 2020",
    ),
]:
    for gene_id in genes:
        family_rows.append(
            {
                "family": family,
                "gene_id": gene_id,
                "source": source,
                "citation": citation,
                "total_counts_all_36_samples": int(gene_totals.get(gene_id, 0)),
                "passes_global_total_count_50": bool(gene_totals.get(gene_id, 0) >= 50),
            }
        )
family_table = pd.DataFrame(family_rows)
family_table.to_csv(OUT / "family_gene_sets.csv", index=False)


def extract_family_values(result_tables, analysis_label, apply_count_reasons):
    rows = []
    for comparison in comparison_order:
        result = result_tables[comparison].copy()
        result["gene_id"] = result["gene_id"].astype(str).str.upper()
        result = result.set_index("gene_id")
        selected_samples = comparison_samples[comparison]
        contrast_totals = counts.loc[selected_samples].sum(axis=0)
        for family, genes in (("HSF", HSF_GENES), ("HSP20", HSP20_GENES)):
            for gene_id in genes:
                total_all = int(gene_totals.get(gene_id, 0))
                total_contrast = int(contrast_totals.get(gene_id, 0))
                if gene_id in result.index:
                    record = result.loc[gene_id]
                    row = {
                        "analysis": analysis_label,
                        "comparison": comparison,
                        "family": family,
                        "gene_id": gene_id,
                        "available_for_test": bool(np.isfinite(record["log2FoldChange"])),
                        "exclusion_reason": "",
                        "total_counts_all_36_samples": total_all,
                        "total_counts_in_contrast": total_contrast,
                        "baseMean": record.get("baseMean", np.nan),
                        "log2FoldChange": record.get("log2FoldChange", np.nan),
                        "lfcSE": record.get("lfcSE", np.nan),
                        "stat": record.get("stat", np.nan),
                        "pvalue": record.get("pvalue", np.nan),
                        "padj": record.get("padj", np.nan),
                    }
                else:
                    if apply_count_reasons and total_all < 50:
                        reason = "global_total_counts_below_50"
                    elif apply_count_reasons and total_contrast < 10:
                        reason = "contrast_total_counts_below_10"
                    else:
                        reason = "not_present_in_saved_result_table"
                    row = {
                        "analysis": analysis_label,
                        "comparison": comparison,
                        "family": family,
                        "gene_id": gene_id,
                        "available_for_test": False,
                        "exclusion_reason": reason,
                        "total_counts_all_36_samples": total_all,
                        "total_counts_in_contrast": total_contrast,
                        "baseMean": np.nan,
                        "log2FoldChange": np.nan,
                        "lfcSE": np.nan,
                        "stat": np.nan,
                        "pvalue": np.nan,
                        "padj": np.nan,
                    }
                rows.append(row)
    return pd.DataFrame(rows)


primary_gene_values = extract_family_values(
    primary_results, "primary_total_count_filter", apply_count_reasons=True
)
primary_gene_values.to_csv(OUT / "HSF_HSP20_gene_level_primary.csv", index=False)

saved_results = {
    comparison: pd.read_csv(SAVED / f"DE_{comparison}.csv")
    for comparison in comparison_order
}
saved_gene_values = extract_family_values(
    saved_results, "saved_module2_cv_filter", apply_count_reasons=False
)
saved_gene_values.to_csv(
    OUT / "HSF_HSP20_gene_level_saved_module2_sensitivity.csv", index=False
)


def rank_sum_summary(gene_values, analysis_label):
    summary_rows = []
    for comparison in comparison_order:
        subset = gene_values[
            (gene_values["comparison"] == comparison)
            & gene_values["available_for_test"]
        ]
        hsf = subset.loc[subset["family"] == "HSF", "log2FoldChange"].dropna().to_numpy()
        hsp20 = subset.loc[
            subset["family"] == "HSP20", "log2FoldChange"
        ].dropna().to_numpy()
        combined = np.concatenate([hsf, hsp20])
        tied = len(np.unique(combined)) < len(combined)
        method = "asymptotic" if tied else "exact"
        test = mannwhitneyu(hsf, hsp20, alternative="two-sided", method=method)
        u_hsf = float(test.statistic)
        rank_sum_hsf = float(rankdata(combined)[: len(hsf)].sum())
        rank_biserial = 2 * u_hsf / (len(hsf) * len(hsp20)) - 1
        summary_rows.append(
            {
                "analysis": analysis_label,
                "comparison": comparison,
                "median_log2FC_HSF": float(np.median(hsf)),
                "median_log2FC_HSP20": float(np.median(hsp20)),
                "median_difference_HSP20_minus_HSF": float(
                    np.median(hsp20) - np.median(hsf)
                ),
                "n_HSF": len(hsf),
                "n_HSP20": len(hsp20),
                "W_Mann_Whitney_U_for_HSF": u_hsf,
                "rank_sum_HSF": rank_sum_hsf,
                "raw_p_two_sided": float(test.pvalue),
                "BH_adjusted_p_across_7": np.nan,
                "rank_biserial_HSF_vs_HSP20": float(rank_biserial),
                "common_language_P_HSF_gt_HSP20": float(
                    u_hsf / (len(hsf) * len(hsp20))
                ),
                "pvalue_method": method,
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary["BH_adjusted_p_across_7"] = bh_adjust(summary["raw_p_two_sided"])
    summary["supports_proposed_separation"] = (
        (summary["median_log2FC_HSF"] <= 0)
        & (summary["median_log2FC_HSP20"] > 0)
        & (summary["BH_adjusted_p_across_7"] < 0.05)
        & (summary["rank_biserial_HSF_vs_HSP20"] < 0)
    )
    return summary


primary_summary = rank_sum_summary(
    primary_gene_values, "primary_total_count_filter"
)
primary_summary.to_csv(OUT / "HSF_HSP20_rank_sum_primary.csv", index=False)

saved_summary = rank_sum_summary(
    saved_gene_values, "saved_module2_cv_filter_sensitivity"
)
saved_summary.to_csv(
    OUT / "HSF_HSP20_rank_sum_saved_module2_sensitivity.csv", index=False
)


# Requested Leaves P3 genes from the saved Module 2 result, with the new rerun
# alongside it to make the provenance and sensitivity explicit.
requested_symbols = {
    "AT2G26150": "HSFA2",
    "AT4G11660": "HSFB2b",
    "AT1G74310": "HSP101",
}
saved_leaves_p3 = saved_results["leaves_p3"].set_index("gene_id")
primary_leaves_p3 = primary_results["leaves_p3"].set_index("gene_id")
requested_rows = []
for gene_id, symbol in requested_symbols.items():
    row = {"gene_id": gene_id, "symbol": symbol}
    for prefix, table in (
        ("saved_module2", saved_leaves_p3),
        ("primary_rerun", primary_leaves_p3),
    ):
        if gene_id in table.index:
            record = table.loc[gene_id]
            for column in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
                row[f"{prefix}_{column}"] = record.get(column, np.nan)
        else:
            for column in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
                row[f"{prefix}_{column}"] = np.nan
    requested_rows.append(row)
requested = pd.DataFrame(requested_rows)
requested.to_csv(OUT / "Leaves_P3_requested_genes.csv", index=False)


# Copy the saved Module 2 all-gene results and create both the stringent course
# sigs files and the broader two-fold sigs files for convenient sharing.
for comparison in comparison_order:
    result = saved_results[comparison].copy()
    result.to_csv(SAVED_FILES / f"all_gene_results_{comparison}.csv", index=False)
    if comparison == "global":
        result.to_csv(SAVED_FILES / "all_gene_results.csv", index=False)
    significant_2fold = result[
        (result["padj"] < 0.05) & (result["log2FoldChange"].abs() > 1)
    ].copy()
    significant_4fold = result[
        (result["padj"] < 0.05) & (result["log2FoldChange"].abs() > 2)
    ].copy()
    significant_2fold.to_csv(
        SAVED_FILES / f"sigs_{comparison}_FDR05_absLFC1.csv", index=False
    )
    significant_4fold.to_csv(
        SAVED_FILES / f"sigs_{comparison}_FDR05_absLFC2.csv", index=False
    )


# Compact plot for the proposal/preliminary-data discussion.
sns.set_theme(style="whitegrid", context="talk")
plot_data = primary_gene_values[primary_gene_values["available_for_test"]].copy()
pretty = {
    "global": "Global",
    "leaves_p1": "Leaves P1",
    "leaves_p2": "Leaves P2",
    "leaves_p3": "Leaves P3",
    "roots_p1": "Roots P1",
    "roots_p2": "Roots P2",
    "roots_p3": "Roots P3",
}
plot_data["contrast_label"] = pd.Categorical(
    plot_data["comparison"].map(pretty),
    categories=[pretty[value] for value in comparison_order],
    ordered=True,
)
figure, axis = plt.subplots(figsize=(13, 6.8))
sns.boxplot(
    data=plot_data,
    x="contrast_label",
    y="log2FoldChange",
    hue="family",
    palette={"HSF": "#0072B2", "HSP20": "#D55E00"},
    showfliers=False,
    width=0.68,
    ax=axis,
)
sns.stripplot(
    data=plot_data,
    x="contrast_label",
    y="log2FoldChange",
    hue="family",
    dodge=True,
    palette={"HSF": "#0072B2", "HSP20": "#D55E00"},
    alpha=0.72,
    size=4.5,
    linewidth=0.3,
    edgecolor="white",
    ax=axis,
)
handles, labels = axis.get_legend_handles_labels()
axis.legend(handles[:2], labels[:2], title="Gene family", frameon=True)
axis.axhline(0, color="black", linestyle="--", linewidth=1)
axis.set_xlabel("")
axis.set_ylabel("DESeq2 log2 fold change (Flight - Ground)")
axis.set_title("HSF and HSP20 family-level responses across OSD-624 contrasts")
sns.despine()
figure.tight_layout()
figure.savefig(OUT / "HSF_HSP20_log2FC_by_contrast.png", dpi=300)
plt.close(figure)


# One workbook contains the exact handoff tables without adding interpretation
# fields to the raw CSVs.
workbook_path = OUT / "HSF_HSP20_family_test_results.xlsx"
with pd.ExcelWriter(workbook_path, engine="openpyxl") as writer:
    primary_summary.to_excel(writer, sheet_name="Primary rank-sum", index=False)
    saved_summary.to_excel(writer, sheet_name="Module2 sensitivity", index=False)
    primary_gene_values.to_excel(writer, sheet_name="Primary gene values", index=False)
    saved_gene_values.to_excel(writer, sheet_name="Saved gene values", index=False)
    family_table.to_excel(writer, sheet_name="Gene sets", index=False)
    requested.to_excel(writer, sheet_name="Leaves P3 requested", index=False)

workbook = load_workbook(workbook_path)
for worksheet in workbook.worksheets:
    worksheet.freeze_panes = "A2"
    worksheet.auto_filter.ref = worksheet.dimensions
    worksheet.sheet_view.showGridLines = False
    for cell in worksheet[1]:
        cell.font = cell.font.copy(bold=True, color="FFFFFF")
        cell.fill = cell.fill.copy(fill_type="solid", fgColor="1F4D78")
    for column_cells in worksheet.columns:
        values = [str(cell.value) if cell.value is not None else "" for cell in column_cells]
        width = min(max(max(map(len, values)) + 2, 11), 46)
        worksheet.column_dimensions[column_cells[0].column_letter].width = width
workbook.save(workbook_path)


def format_table_for_markdown(frame):
    view = frame.copy()
    for column in [
        "median_log2FC_HSF",
        "median_log2FC_HSP20",
        "median_difference_HSP20_minus_HSF",
        "rank_biserial_HSF_vs_HSP20",
    ]:
        view[column] = view[column].map(lambda value: f"{value:.3f}")
    view["raw_p_two_sided"] = view["raw_p_two_sided"].map(
        lambda value: f"{value:.3g}"
    )
    view["BH_adjusted_p_across_7"] = view["BH_adjusted_p_across_7"].map(
        lambda value: f"{value:.3g}"
    )
    columns = [
        "comparison",
        "median_log2FC_HSF",
        "median_log2FC_HSP20",
        "n_HSF",
        "n_HSP20",
        "W_Mann_Whitney_U_for_HSF",
        "raw_p_two_sided",
        "BH_adjusted_p_across_7",
        "rank_biserial_HSF_vs_HSP20",
    ]
    table = view[columns].astype(str)
    header = "| " + " | ".join(columns) + " |"
    separator = "| " + " | ".join(["---"] * len(columns)) + " |"
    rows = [
        "| " + " | ".join(row) + " |"
        for row in table.itertuples(index=False, name=None)
    ]
    return "\n".join([header, separator, *rows])


supported = primary_summary.loc[
    primary_summary["supports_proposed_separation"], "comparison"
].tolist()
readme = f"""# OSD-624 HSF versus HSP20 family test

## Main analysis

This analysis tests all measurable members of the 21-gene Arabidopsis HSF set against the 19-gene HSP20 set in seven Flight-minus-Ground DESeq2 contrasts. To avoid selecting against near-zero HSF responses, DESeq2 was rerun without the course CV > 0.5 filter. The primary filter retained genes with at least 50 total reads across all 36 samples and at least 10 reads in the relevant contrast.

AT5G54070 (HSF) had only 3 reads across all 36 samples and was not assigned a reliable fold-change estimate. AT5G43840 (HSF) had fewer than 10 reads in Roots P1 and zero reads in Roots P2, so it was not tested in those two contrasts. All 19 HSP20 genes were testable in every contrast.

The two-sided Wilcoxon rank-sum comparison is implemented as a Mann-Whitney test. `W_Mann_Whitney_U_for_HSF` is the R-compatible Mann-Whitney/Wilcoxon statistic for HSF. Rank-biserial values below zero indicate HSP20 values tend to exceed HSF values. P-values are BH-corrected across the seven contrasts.

{format_table_for_markdown(primary_summary)}

Contrasts meeting the prespecified separation pattern (HSF median <= 0, HSP20 median > 0, BH-adjusted p < 0.05, negative rank-biserial effect): {', '.join(supported) if supported else 'none'}.

## Sensitivity analysis

`HSF_HSP20_rank_sum_saved_module2_sensitivity.csv` repeats the test using the previously saved Module 2 result tables. That analysis is secondary because the CV filter retained only 11-12 HSF genes and 15 HSP20 genes, which can bias this specific family comparison.

## Gene-set provenance

- HSF: the 21-gene `HSF_TRANSCRIPTION_FACTOR_FAMILY` record in the PlantGSEA downloadable Arabidopsis gene-family dataset, whose source is TAIR Gene Family: {HSF_SOURCE_URL}
- HSP20: the complete 19-member Arabidopsis small-HSP table in Waters et al. (2008), doi:10.1007/s12192-008-0023-7, cross-checked against Waters (2020), doi:10.1111/nph.16536.

## Requested files

- `Leaves_P3_requested_genes.csv` gives log2FC and padj for HSFA2, HSFB2b, and HSP101 from both the saved Module 2 table and the primary rerun.
- `module2_saved_files/all_gene_results.csv` is the saved global Module 2 DESeq2 result.
- `module2_saved_files/all_gene_results_<contrast>.csv` contains each saved contrast.
- `module2_saved_files/sigs_<contrast>_FDR05_absLFC2.csv` matches the stringent Module 2 cutoff.
- `module2_saved_files/sigs_<contrast>_FDR05_absLFC1.csv` provides the broader two-fold cutoff used in the final interpretation.
"""
(OUT / "README_results.md").write_text(readme, encoding="utf-8")


archive_base = OUT.parent / "family-test-package"
archive_path = Path(shutil.make_archive(str(archive_base), "zip", root_dir=OUT))

print("\nPRIMARY SUMMARY", flush=True)
print(primary_summary.to_string(index=False), flush=True)
print("\nLEAVES P3 REQUESTED GENES", flush=True)
print(requested.to_string(index=False), flush=True)
print(
    json.dumps(
        {
            "output_directory": str(OUT),
            "archive": str(archive_path),
            "primary_summary_rows": len(primary_summary),
            "primary_gene_rows": len(primary_gene_values),
            "supported_contrasts": supported,
        },
        indent=2,
    ),
    flush=True,
)
