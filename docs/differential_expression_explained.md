# Differential Expression — Explained

*Code: `scripts/03_differential_expression.py`. Issue #3.*

This script finds genes that are more active or less active in a tumour than in the same woman's healthy tissue. Then it checks the answer with a second, simpler test.

**Run:** `python scripts/03_differential_expression.py` (run `01_prepare_data.py` first)

---

## `run_deseq()` 

1. **Load the data**: the counts (`counts_raw.csv`), the sample info (`clinical.csv`) and a gene list that turns IDs like `ENSG00000123500` into names like `COL10A1`.
2. **Remove quiet genes**: keep a gene only if it has at least 10 reads in at least 111 samples. Genes that are almost never on can't show a difference.
3. **Compare tumour vs normal with DESeq2**: the formula `~ patient_id + condition` means each tumour is compared with the **same patient's** normal tissue. Normal is the starting point, so a positive number means "higher in the tumour".
4. **Get the results** for each gene:
   - `log2FoldChange`: how big the change is. +1 = twice as high, −1 = half as high.
   - `stat`: how confident the test is. Big positive = clearly up, big negative = clearly down.
   - `padj`: the chance it's a fluke, corrected for testing 20,000 genes. Small = real.
5. **Calm down noisy genes**: genes with very few reads can show big changes by luck, so DESeq2 pulls those numbers toward zero. The original number is kept in `log2FoldChange_raw`.
6. **Add gene names.**
7. **Label each gene** with `label_genes()`.
8. **Double-check** with `full_cohort_ttest()`. A gene is `replicated` if both tests give it the same Up or Down label.
9. **Save** everything to `de_results.csv`.

## `label_genes()` — Up, Down or NS

| Label | Meaning |
|---|---|
| Up | padj below 0.05 and at least 2× higher in tumours |
| Down | padj below 0.05 and at least 2× lower in tumours |
| NS | not significant: everything else |

## `full_cohort_ttest()`  

This uses **all** tumour and normal samples 

1. Read the full counts file and keep the same genes DESeq2 tested.
2. Pick the samples with `select_samples()` from step 1: women only, tumour or normal, one tube per sample.
3. Prepare the numbers the same way step 1 does (`to_integer_counts()` and `size_factors()`), then take the log.
4. For each gene, test if the average tumour value is different from the average normal value (a t-test). Then label Up / Down / NS with the same rules.

Loading file `01_prepare_data.py` since file starts with number and isnt directly callable.

---

## Output: `de_results.csv`

One row per gene.

| Column | Meaning |
|---|---|
| `gene` | gene name |
| `baseMean` | average count across all samples |
| `log2FoldChange` | size of the change (after calming down noisy genes) |
| `log2FoldChange_raw` | size of the change before that |
| `lfcSE` | how uncertain the change is |
| `stat` | confidence score, used to rank genes in step 4 |
| `pvalue`, `padj` | chance it's a fluke, before and after correction |
| `label` | Up / Down / NS |
| `log2FC_ttest`, `t_stat`, `pvalue_ttest`, `padj_ttest`, `label_ttest` | the same results from the double-check |
| `replicated` | True if both tests agree |
