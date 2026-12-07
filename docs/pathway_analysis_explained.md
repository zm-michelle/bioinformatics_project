# Breast Cancer Pathway Analysis

*Code: `scripts/04_pathway_analysis.py`. Issue #4.*

Tests which pathways (gene sets) are enriched in the Tumor vs Normal results from step 3, using GSEA on all genes and ORA on the Up and Down genes.

**Run:** `python scripts/04_pathway_analysis.py` (run `03_differential_expression.py` first)

---

## `load_gene_sets()`

Downloads three gene set libraries from Enrichr with `gseapy.get_library()`:

| Name | Enrichr library | Gene sets |
|---|---|---|
| Hallmark | `MSigDB_Hallmark_2020` | 50 |
| KEGG | `KEGG_2021_Human` | 320 |
| GO_BP | `GO_Biological_Process_2023` | 5,406 |

Each library is a dictionary of `{pathway name: [gene symbols]}`, saved as JSON in `data/raw/gene_sets/`. Later runs read the JSON instead of downloading again.

## `run_gsea()`

1. **Load** `de_results.csv` from step 3.
2. **One gene per symbol**: the gene sets use symbols, but the DE results use Ensembl IDs, and 10 symbols map to more than one ID. Rows with no symbol or no Wald stat are dropped. For repeated symbols, the row with the largest |Wald stat| is kept (20,515 genes).
3. **GSEA** (`gseapy.prerank`): all genes are ranked by Wald stat, most up in Tumor first. For each gene set, GSEA checks whether its genes sit near the top or bottom of the ranking. Only gene sets with 15–500 genes are tested. Significance comes from 1,000 permutations (`seed=123`).
   - `NES`: normalized enrichment score. Positive = up in Tumor, negative = down.
   - `FDR q-val`: false discovery rate. Below 0.05 counts as significant.
   - The Wald stat is used instead of the fold change because it accounts for both the size of the change and its uncertainty.
4. **ORA** (`gseapy.enrich`): the Up genes and the Down genes are tested separately. For each gene set, a hypergeometric (Fisher's exact) test asks whether it contains more of those genes than expected by chance. The background is all 20,515 tested genes, not the whole genome, so genes that were never testable can't inflate the results.
5. **Leading-edge genes**: the leading edge is the subset of a gene set's genes that drive its GSEA score. For the top 10 up and top 10 down gene sets in each library (FDR < 0.05, ranked by |NES|), each leading-edge gene gets its own row with its fold change, Wald stat, padj and label.
6. **Driver genes**: counts how many of those top gene sets each leading-edge gene appears in.
7. **Save** the four tables below.

---

## Outputs

| File | Contents |
|---|---|
| `gsea_results.csv` | every gene set in each library: ES, NES, p-value, FDR, FWER, leading-edge genes |
| `ora_results.csv` | every gene set, for Up and Down genes: overlap, p-value, adjusted p-value, odds ratio, overlapping genes |
| `leading_edge_genes.csv` | one row per (top gene set, leading-edge gene), with the gene's fold change, Wald stat, padj and label |
| `leading_edge_drivers.csv` | one row per leading-edge gene: number of top gene sets it appears in, fold change, label |
