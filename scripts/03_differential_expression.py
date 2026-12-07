import importlib.util
from pathlib import Path

import pandas as pd
import numpy as np
from scipy import stats as sp_stats
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Script names start with a number, so load 01_prepare_data.py from its path
_spec = importlib.util.spec_from_file_location(
    "prepare_data", Path(__file__).resolve().parent / "01_prepare_data.py"
)
prep = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(prep)


def label_genes(log2fc, padj):

    labels = pd.Series("NS", index=log2fc.index)
    significant = (padj < 0.05) & (log2fc.abs() >= 1)
    labels[significant & (log2fc > 0)] = "Up"
    labels[significant & (log2fc < 0)] = "Down"
    return labels


def full_cohort_ttest(full_counts, clinical_matrix, genes):
    "Welch t-test, all tumors vs all normals, on log2 size-factor normalized counts"

    #Read file and separate by tab 
    Counts_log = pd.read_csv(full_counts, sep="\t", index_col=0)
    Counts_log = Counts_log.loc[Counts_log.index.intersection(genes)]

    #Read file and separate by tab, indexed by sampleID
    Clinical = pd.read_csv(clinical_matrix, sep="\t", index_col=0)

    # Keep female primary tumors (01) and normals (11), one vial per sample
    barcodes = prep.select_samples(prep.parse_barcodes(Counts_log.columns), Clinical)
    is_tumor = (barcodes["type_code"] == "01").values
    print("Full cohort:", is_tumor.sum(), "tumors,", (~is_tumor).sum(), "normals")

    # Undo the log, then normalize the same way as 01_prepare_data.py
    Counts_int = prep.to_integer_counts(Counts_log.loc[:, barcodes.index])
    sample_size_factors = prep.size_factors(Counts_int)
    Count_size_log = np.log2(Counts_int.div(sample_size_factors, axis="columns") + 1)

    tumor = Count_size_log.loc[:, is_tumor]
    normal = Count_size_log.loc[:, ~is_tumor]
    t_stat, p_value = sp_stats.ttest_ind(tumor, normal, axis=1, equal_var=False)

    ttest = pd.DataFrame({
        "log2FC_ttest": tumor.mean(axis=1) - normal.mean(axis=1),
        "t_stat": t_stat,
        "pvalue_ttest": p_value,
    }, index=Count_size_log.index)
    ttest["padj_ttest"] = multipletests(ttest["pvalue_ttest"], method="fdr_bh")[1]
    ttest["label_ttest"] = label_genes(ttest["log2FC_ttest"], ttest["padj_ttest"])
    return ttest


def run_deseq(
        counts, clinical,
        full_counts="data/raw/TCGA-BRCA.star_counts.tsv.gz",
        clinical_matrix="data/raw/BRCA_clinicalMatrix.tsv",
        gene_map="data/raw/gencode.v36.annotation.gtf.gene.probemap"):
    "Run differential expression with PyDESeq2"

    #Read the raw integer counts 
    Counts_raw = pd.read_csv(counts, index_col=0)

    # Read the clinical table
    Clinical = pd.read_csv(clinical, index_col=0)

    # Read the gene annotation  
    Genes = pd.read_csv(gene_map, sep="\t", index_col=0)

    # Keep genes with at least 10 reads in at least 112 samples 
    min_samples = Clinical["condition"].value_counts().min()
    keep = (Counts_raw >= 10).sum(axis=1) >= min_samples
    counts_kept = Counts_raw.loc[keep]
    print(Counts_raw.shape, "->", counts_kept.shape)

    # PyDESeq2 shapiong
    counts_for_pydeseq2 = counts_kept.T.copy()

    # Align metadata rows with the count-table samples
    metadata = Clinical.loc[counts_for_pydeseq2.index].copy()
    metadata = metadata.rename(columns={"_PATIENT": "patient_id"})
    assert counts_for_pydeseq2.index.equals(metadata.index)

    metadata["condition"] = pd.Categorical(
        metadata["condition"], categories=["Normal", "Tumor"]
    )

    dds = DeseqDataSet(
        counts=counts_for_pydeseq2,
        metadata=metadata[["patient_id", "condition"]],
        design="~ patient_id + condition",
        refit_cooks=True,
    )

    # Size factors, dispersions, model fit and outliers
    dds.deseq2()

    # Wald test for Tumor vs Normal
    stats = DeseqStats(dds, contrast=["condition", "Tumor", "Normal"], alpha=0.05)
    stats.summary()
    results = stats.results_df.copy()

    # Shrink the log2 fold changes to avoid noise becoming too prominent
    results = results.rename(columns={"log2FoldChange": "log2FoldChange_raw"})
    stats.lfc_shrink(coeff="condition[T.Tumor]")
    results["log2FoldChange"] = stats.results_df["log2FoldChange"]

    # Add gene symbols
    results.insert(0, "gene", Genes["gene"].reindex(results.index).values)

    # Label each gene Up, Down or NS
    results["label"] = label_genes(results["log2FoldChange"], results["padj"])

    results = results.sort_values("padj")
    print(results["label"].value_counts())
    print(results.head(10)[["gene", "log2FoldChange", "padj"]])

    # Replicate with a simple t-test on the full cohort (every tumor and normal sample,
    # not just the pairs), using the same genes that went into DESeq2
    ttest = full_cohort_ttest(full_counts, clinical_matrix, results.index)
    results = results.join(ttest)

    # Count genes that get the same Up / Down label in both tests
    called = results["label"] != "NS"
    replicated = called & (results["label"] == results["label_ttest"])
    results["replicated"] = replicated
    print(f"Replicated in the full cohort: {replicated.sum()} of {called.sum()} Up/Down genes")
    print("log2FC correlation, DESeq2 vs t-test:",
          round(results["log2FoldChange"].corr(results["log2FC_ttest"]), 3))

    # Save the full results table for 04_pathway_analysis.py and the plots
    results.to_csv("de_results.csv", index_label="Ensembl_ID")

    return results


if __name__ == "__main__":
    run_deseq(
        "counts_raw.csv",
        "clinical.csv",
    )
