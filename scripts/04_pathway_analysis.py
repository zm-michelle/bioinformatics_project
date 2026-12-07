import os
import json

import pandas as pd
import gseapy as gp


# Enrichr names of the three gene set collections
GENE_SET_LIBRARIES = {
    "Hallmark": "MSigDB_Hallmark_2020",
    "KEGG": "KEGG_2021_Human",
    "GO_BP": "GO_Biological_Process_2023",
}


def load_gene_sets(gene_set_dir="data/raw/gene_sets"):
    "Download each gene set library once, then read it from disk"

    os.makedirs(gene_set_dir, exist_ok=True)
    gene_sets = {}

    for short_name, library in GENE_SET_LIBRARIES.items():
        path = os.path.join(gene_set_dir, f"{library}.json")

        if os.path.exists(path):
            with open(path) as f:
                gene_sets[short_name] = json.load(f)
        else:
            # Download from Enrichr: {pathway name: [gene symbols]}
            gene_sets[short_name] = gp.get_library(name=library, organism="Human")
            with open(path, "w") as f:
                json.dump(gene_sets[short_name], f)

        print(short_name, len(gene_sets[short_name]), "gene sets")

    return gene_sets


def run_gsea(de_results, top_n=10):
    """Run pathway enrichment on the differential expression results."""

    #Read the DESeq2 results made by 03_differential_expression.py
    DE = pd.read_csv(de_results, index_col=0)

    # Keep one row per symbol & drop genes with no symbol or wald test
    DE = DE.dropna(subset=["gene", "stat"])
    DE = DE.loc[DE["stat"].abs().sort_values(ascending=False).index]
    DE = DE.drop_duplicates(subset="gene", keep="first").set_index("gene")
    print("Genes with a unique symbol:", len(DE))

    gene_sets = load_gene_sets()

    # GSEA: rank every gene by the Wald stat 
    ranking = DE["stat"].sort_values(ascending=False)

    gsea_tables = []
    for short_name, sets in gene_sets.items():
        pre = gp.prerank(
            rnk=ranking,
            gene_sets=sets,
            min_size=15,
            max_size=500,
            permutation_num=1000,
            seed=123,
            threads=4,
            outdir=None,
            no_plot=True,
        )
        table = pre.res2d.copy()
        table.insert(0, "library", short_name)
        gsea_tables.append(table)

    GSEA = pd.concat(gsea_tables, ignore_index=True).drop(columns="Name")
    for column in ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"]:
        GSEA[column] = pd.to_numeric(GSEA[column])
    GSEA = GSEA.sort_values(["library", "FDR q-val", "NES"],
                            ascending=[True, True, False])

    print("GSEA pathways with FDR < 0.05:")
    print(GSEA[GSEA["FDR q-val"] < 0.05].groupby("library").size())

    # ORA: genes over-represented in a pathway
    background = DE.index.tolist()

    ora_tables = []

    for direction in ["Up", "Down"]:
        genes = DE.index[DE["label"] == direction].tolist()
        for short_name, sets in gene_sets.items():
            enr = gp.enrich(
                gene_list=genes,
                gene_sets=sets,
                background=background,
                cutoff=1,
                outdir=None,
                no_plot=True,
            )
            table = enr.results.copy()
            table["Gene_set"] = short_name
            table.insert(0, "direction", direction)
            ora_tables.append(table)

    ORA = pd.concat(ora_tables, ignore_index=True)
    ORA = ORA.rename(columns={"Gene_set": "library"})
    ORA = ORA.sort_values(["direction", "library", "Adjusted P-value"])

    print("ORA pathways with adjusted p < 0.05:")
    print(ORA[ORA["Adjusted P-value"] < 0.05].groupby(["direction", "library"]).size())

    # Take the top pathways up in Tumor and the top pathways down in Tumor 
    top = (
        GSEA[GSEA["FDR q-val"] < 0.05]
        .assign(direction=lambda d: d["NES"].gt(0).map({True: "Up", False: "Down"}),
                abs_NES=lambda d: d["NES"].abs())
        .sort_values("abs_NES", ascending=False)
        .groupby(["library", "direction"])
        .head(top_n)
    )

    leading = top[["library", "direction", "Term", "NES", "FDR q-val", "Lead_genes"]].copy()
    leading["gene"] = leading["Lead_genes"].str.split(";")
    leading = leading.explode("gene").drop(columns="Lead_genes")
    leading = leading.join(
        DE[["log2FoldChange", "stat", "padj", "label"]], on="gene"
    )

    # Genes that show up in the leading edge of many top pathways
    drivers = (
        leading.groupby("gene")
        .agg(n_pathways=("Term", "nunique"),
             log2FoldChange=("log2FoldChange", "first"),
             label=("label", "first"))
        .sort_values("n_pathways", ascending=False)
    )

    for _, row in top.groupby(["library", "direction"]).head(2).iterrows():
        genes = leading.loc[
            (leading["library"] == row["library"]) & (leading["Term"] == row["Term"])
        ].sort_values("stat", key=abs, ascending=False)["gene"].head(8)

    print("Genes in the most top-pathway leading edges:")
    print(drivers.head(15))

    # Save the tables for the plots
    GSEA.to_csv("gsea_results.csv", index=False)
    ORA.to_csv("ora_results.csv", index=False)
    leading.to_csv("leading_edge_genes.csv", index=False)
    drivers.to_csv("leading_edge_drivers.csv")

    return GSEA, ORA, leading


if __name__ == "__main__":
    run_gsea("de_results.csv")
