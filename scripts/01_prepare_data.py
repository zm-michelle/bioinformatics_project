import pandas as pd
import numpy as np


def to_integer_counts(log_counts):
    "The counts file stores log2(count + 1), so undo the log and convert counts to int"

    return np.round(2 ** log_counts - 1).astype(np.int64)


def parse_barcodes(barcodes):
    "Split TCGA barcodes like TCGA-BH-A0BD-01A into patient, sample type and vial"

    barcodes = pd.Index([str(barcode) for barcode in barcodes])
    parts = barcodes.str.split("-")

    table = pd.DataFrame(index=barcodes)
    table["patient"] = parts.str[:3].str.join("-")
    table["type_code"] = parts.str[3].str[:2]
    table["vial"] = parts.str[3].str[2:]
    table["sample_id"] = table["patient"] + "-" + table["type_code"]
    return table


def size_factors(counts):
    "Median-of-ratios size factors (same as DESeq2), counts are genes x samples"

    # Geometric mean of each gene, using only genes with no zeros
    expressed = counts.loc[(counts > 0).all(axis=1)]
    log_counts = np.log(expressed)
    log_geo_means = log_counts.mean(axis=1)

    # Each sample's size factor is its median ratio to the geometric means
    return np.exp(log_counts.sub(log_geo_means, axis=0).median(axis=0))


def select_samples(meta, clinical):
    "Keep female tumor (01) and normal (11) samples that are in clinical, one vial per sample"
    # NOTE: See ReadME for female only preprocessing reason 
    selected = meta[meta["type_code"].isin(["01", "11"])]
    selected = selected[selected["sample_id"].isin(clinical.index)]

    #keeps female samples only
    gender = clinical["gender"].reindex(selected["sample_id"]).values
    selected = selected[gender == "FEMALE"]

    # keeps the first vial when a sample was sequenced more than once
    selected = selected.sort_values("vial")
    selected = selected[~selected["sample_id"].duplicated()]
    return selected.loc[meta.index.intersection(selected.index, sort=False)]


def annotate_samples(selected, clinical):
    "Add PAM50 subtype and whether the patient has bothtumor and normal sample"

    annotated = selected.copy()

    # PAM50 is only called on tumors, so normals get their own label
    pam50 = clinical["PAM50Call_RNAseq"].reindex(annotated["sample_id"]).values
    annotated["pam50"] = np.where(annotated["type_code"] == "11", "NormalTissue", pam50)

    #paired = the patient has both a 01 and an 11 sample
    types_per_patient = annotated.groupby("patient")["type_code"].agg(set)
    annotated["paired"] = annotated["patient"].map(
        lambda patient: {"01", "11"}.issubset(types_per_patient[patient])
    )
    return annotated


def prepare_data(counts_path, clinical_path):
    """Load raw counts and clinical data, return cleaned tables."""

    #Read file and separate by tab
    Counts_log = pd.read_csv(counts_path, sep="\t", index_col=0)
    #convert counts to int
    Counts_int = to_integer_counts(Counts_log)

    #Read file and separate by tab
    Clinical = pd.read_csv(clinical_path, sep="\t")

    #keeps female patients only, male breast cancer is too rare to compare
    Clinical = Clinical[Clinical["gender"] == "FEMALE"].copy()

    #keeps patient duplicates
    doubles = Clinical[Clinical["_PATIENT"].duplicated(keep=False)].copy()

    #keeps 1 and 11 samples only
    doubles = doubles[doubles["sample_type_id"].isin([1, 11])].copy()

    #keeps patients with 1 and 11 samples
    paired = doubles.groupby("_PATIENT").filter(
        lambda patient: {1, 11}.issubset(set(patient["sample_type_id"]))
    )

    # Parse the count-table headers into patient + sample-type keys
    barcodes = parse_barcodes(Counts_int.columns)
    barcodes = barcodes[barcodes["type_code"].isin(["01", "11"])]
    count_keys = set(zip(barcodes["patient"], barcodes["type_code"].astype(int)))

    # Keep the full Clinical rows that have counts
    matched = paired.loc[
        [
            (patient, int(sample_type)) in count_keys
            for patient, sample_type in zip(
                paired["_PATIENT"], paired["sample_type_id"]
            )
        ]
    ].copy()

    # Keep only patients who still have both types after matching
    paired_counts = matched.groupby("_PATIENT").filter(
        lambda group: {1, 11}.issubset(set(group["sample_type_id"]))
    )

    # Keep pairs whose tumor sample has a PAM50 call
    patients_with_tumor_pam50 = paired_counts.loc[
        (paired_counts["sample_type_id"] == 1)
        & paired_counts["PAM50Call_RNAseq"].notna(),
        "_PATIENT"
    ].unique()

    paired_pam50 = paired_counts[
        paired_counts["_PATIENT"].isin(patients_with_tumor_pam50)
    ].copy()

    # Match each sampleID to one full count-table barcode
    count_columns = [str(col) for col in Counts_int.columns]
    mapping_rows = []

    for _, row in paired_pam50.iterrows():
        sample_id = str(row["sampleID"])
        clinical_barcode = row["bcr_sample_barcode"]

        candidates = [
            col for col in count_columns
            if col.startswith(sample_id)
        ]

        if pd.notna(clinical_barcode) and str(clinical_barcode) in candidates:
            chosen = str(clinical_barcode)
        elif len(candidates) == 1:
            chosen = candidates[0]
        elif (
            sample_id == "TCGA-A7-A13G-01"
            and sample_id + "A" in candidates
        ):
            # Use vial A for this sample because Clinical doesn't specify the vial
            chosen = sample_id + "A"
        else:
            raise ValueError(
                f"Could not choose one count barcode for {sample_id}: {candidates}"
            )

        mapping_rows.append({
            "sampleID": sample_id,
            "count_barcode": chosen
        })

    sample_map = pd.DataFrame(mapping_rows)

    # Check that every sample has a unique ID and count column
    assert sample_map["sampleID"].is_unique
    assert sample_map["count_barcode"].is_unique

    # Keep only the selected count columns and rename them to sampleID
    counts_224 = Counts_int.loc[
        :, sample_map["count_barcode"].tolist()
    ].copy()
    counts_224.columns = sample_map["sampleID"].tolist()

    # Clinical rows in the same order as the count columns
    clinical_224 = paired_pam50.set_index("sampleID").loc[
        sample_map["sampleID"],
        ["_PATIENT", "sample_type_id", "PAM50Call_RNAseq"]
    ].copy()

    clinical_224["condition"] = clinical_224["sample_type_id"].map(
        {1: "Tumor", 11: "Normal"}
    )

    assert counts_224.columns.equals(clinical_224.index)

    counts_filtered = counts_224.loc[counts_224.sum(axis=1) > 0]
    print(counts_filtered.shape)
    print(counts_224.shape)
 
    #Eestimate size factors on the genes that have at least one read
    sample_size_factors = size_factors(counts_filtered)

 
    Count_size = counts_224.div(sample_size_factors.reindex(counts_224.columns), axis="columns")
    Count_size_log = np.log2(Count_size + 1)

    
    counts_224.to_csv("counts_raw.csv", index_label="Ensembl_ID")
    Count_size.to_csv("counts_size_factor_normalized.csv", index_label="Ensembl_ID")
    Count_size_log.to_csv("counts_size_factor_log2.csv", index_label="Ensembl_ID")
    clinical_224.to_csv("clinical.csv", index_label=False)



    
if __name__ == "__main__":
    prepare_data(
        "data/raw/TCGA-BRCA.star_counts.tsv.gz",
        "data/raw/BRCA_clinicalMatrix.tsv",
    )
