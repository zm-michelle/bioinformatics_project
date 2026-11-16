import pandas as pd
import numpy as np
from pydeseq2.dds import DeseqDataSet


def prepare_data(counts_path, clinical_path):
    """Load raw counts and clinical data, return cleaned tables."""

    #Read file and separate by tab
    Counts_int = pd.read_csv(counts_path, sep="\t", index_col=0).astype(int)
    #convert counts to int

    #Read file and separate by tab
    Clinical = pd.read_csv(clinical_path, sep="\t")

    #keeps patient duplicates
    doubles = Clinical[Clinical["_PATIENT"].duplicated(keep=False)].copy()

    #keeps 1 and 11 samples only
    doubles = doubles[doubles["sample_type_id"].isin([1, 11])].copy()

    #keeps patients with 1 and 11 samples
    paired = doubles.groupby("_PATIENT").filter(
        lambda patient: {1, 11}.issubset(set(patient["sample_type_id"]))
    )

    # Parse the count-table headers into patient + sample-type keys
    count_keys = set()
    for barcode in Counts_int.columns:
        parts = str(barcode).split("-")
        if len(parts) >= 4 and parts[3][:2] in ("01", "11"):
            count_keys.add(("-".join(parts[:3]), int(parts[3][:2])))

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

    #Make a seprate file for the medain-of-ratios and size factors and log normalize
    # PyDESeq2 expects samples as rows, genes as columns 
    counts_for_pydeseq2 = counts_filtered.T.copy()

    # Align metadata rows with the count-table samples
    metadata = clinical_224.copy()
    if "sampleID" in metadata.columns:
        metadata = metadata.set_index("sampleID")
    metadata = metadata.loc[counts_for_pydeseq2.index].copy()

    # Set up the paired-sample design
    metadata = metadata.rename(columns={"_PATIENT": "patient_id"})
    metadata["condition"] = metadata["sample_type_id"].map({
        1: "Tumor",
        11: "Normal"
    })

    dds = DeseqDataSet(
        counts=counts_for_pydeseq2,
        metadata=metadata,
        design="~ patient_id + condition",
        size_factors_fit_type="ratio"
    )

    # Estimate size factors
    dds.fit_size_factors(fit_type="ratio")
    size_factors = dds.obs["size_factors"]

    # Make separate tables; counts_224 stays unchanged
    Count_size = counts_224.div(size_factors.reindex(counts_224.columns), axis="columns")
    Count_size_log = np.log2(Count_size + 1)

    # Save all three tables, including the gene IDs in the index
    counts_224.to_csv("counts_raw.csv", index_label="Ensembl_ID")
    Count_size.to_csv("counts_size_factor_normalized.csv", index_label="Ensembl_ID")
    Count_size_log.to_csv("counts_size_factor_log2.csv", index_label="Ensembl_ID")
    clinical_224.to_csv("clinical.csv", index_label=False)



    
if __name__ == "__main__":
    prepare_data(
        "data/raw/TCGA-BRCA.star_counts.tsv.gz",
        "data/raw/BRCA_clinicalMatrix.tsv",
    )
