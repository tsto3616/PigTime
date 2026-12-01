import pandas as pd
import numpy as np
import pickle as pkl
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

counts_df = pd.read_csv("D:/TempPig/GSE225056_Pig_count_5prime.txt/GSE225056_Pig_count_5prime.txt",
                           sep="\t")
metadata = pd.read_csv("metadata_labels.csv", sep=",")

# Label is the shared index for both  
metadata = metadata.set_index("Label")

# skipped filtering out low count genes as done before by original authors

# make it work for the data for DESeq2
counts_df = counts_df.T

# 1. Subset metadata & counts to all 7 sequential stages
stages = ["Oocyte", "Zygote", "Two-cell", "Four-cell", "Day-2", "Day-3", "Morula"]
meta_seq = metadata.loc[metadata["Tissue"].isin(stages)].copy()

# Set explicit chronological order for the developmental stages
meta_seq["Tissue"] = pd.Categorical(meta_seq["Tissue"], categories=stages, ordered=True)
counts_seq = counts_df.loc[meta_seq.index].copy()

# 2. Fit a SINGLE joint PyDESeq2 model across all 7 stages together
# (Normalized across all stages simultaneously so expression values are directly comparable)
inference = DefaultInference(n_cpus=8)
dds_seq = DeseqDataSet(
    counts=counts_seq,
    metadata=meta_seq,
    design="~ Tissue",
    refit_cooks=True,
    inference=inference,
)
dds_seq.deseq2()

# Define your sequential comparisons (6 consecutive transitions across the 7 stages)
transitions = [
    ("Zygote", "Oocyte"),
    ("Two-cell", "Zygote"),
    ("Four-cell", "Two-cell"),
    ("Day-2", "Four-cell"),
    ("Day-3", "Day-2"),
    ("Morula", "Day-3"),
]

deg_sets = []

for stage_b, stage_a in transitions:
    # Run Wald test comparing stage_b vs stage_a
    stat_res = DeseqStats(
        dds_seq,
        contrast=["Tissue", stage_b, stage_a],
        inference=inference
    )
    stat_res.summary()
    
    # this is to keep a log of potential issues  
    res = stat_res.results_df.copy()
    res["dispersion"] = dds_seq.var["dispersions"]

    # Build a step-by-step gene count audit
    audit = pd.DataFrame({
        "Step": [
            "1. Starting input matrix (all annotated genes)",
            "2. Expressed in >= 1 sample (baseMean > 0)",
            "3. Valid dispersion estimated",
            "4. Valid raw p-value (passed Cook's outlier check)",
            "5. Valid adjusted p-value (passed independent filtering)",
            "6. Significantly differentially expressed (padj < 0.05)"
        ],
        "Gene_Count": [
            len(res),
            (res["baseMean"] > 0).sum(),
            res["dispersion"].notna().sum(),
            res["pvalue"].notna().sum(),
            res["padj"].notna().sum(),
            (res["padj"] < 0.05).sum()
        ]
    })

    audit["Dropped_At_Step"] = audit["Gene_Count"].diff().fillna(0).abs().astype(int)
    print(audit.to_string(index=False))

    audit.to_csv("Global_loss_audit_vs_kept.csv")
    
    res_df = stat_res.results_df
    
    # Filter for significant DEGs (standard thresholds: padj < 0.05 & |log2FC| > 1)
    sig_genes = res_df[
        (res_df["padj"] < 0.05) & (res_df["log2FoldChange"].abs() > 1)
    ].index.tolist()
    
    deg_sets.append(set(sig_genes))

# Combine all unique DEGs across all transitions (retains + reclaims stage-specific genes)
combined_deg_genes = sorted(list(set.union(*deg_sets)))
print(f"Total combined unique DEGs: {len(combined_deg_genes)}")

# 3. Extract unified normalized counts & log2(norm + 1) for ALL retained + reclaimed DEGs
norm_counts = pd.DataFrame(
    dds_seq.layers["normed_counts"],
    index=dds_seq.obs_names,
    columns=dds_seq.var_names
)


# Filter to your combined DEG set (includes reclaimed dropouts)
deg_norm_counts = norm_counts[combined_deg_genes]
deg_log2_norm = np.log2(deg_norm_counts + 1)

# 4. Save sample-level normalized time-series matrix (with Label & Tissue)
sample_timeseries = meta_seq[["Tissue"]].join(deg_log2_norm)
sample_timeseries.index.name = "Label"
sample_timeseries.to_csv("Sequential_DEGs_log2Norm_by_Sample.csv")

# 5. Compute stage-averaged trajectory per gene (Oocyte -> Zygote -> 2-cell)
# Useful for line plots, heatmaps, and k-means/hierarchical trajectory clustering
stage_means = sample_timeseries.groupby("Tissue", observed=True).mean().T
stage_means.index.name = "Gene"
stage_means.to_csv("Sequential_DEGs_Stage_Means.csv")

# 6. Extract sequential contrasts from the SAME joint model
# Step A: Zygote vs Oocyte
stat_step1 = DeseqStats(dds_seq, contrast=["Tissue", "Zygote", "Oocyte"], inference=inference)
stat_step1.summary()
res_step1 = stat_step1.results_df.loc[combined_deg_genes]

# Step B: 2-cell vs Zygote
stat_step2 = DeseqStats(dds_seq, contrast=["Tissue", "Two-cell", "Zygote"], inference=inference)
stat_step2.summary()
res_step2 = stat_step2.results_df.loc[combined_deg_genes]

# Step C: 4-cell vs 2-cell
stat_step3 = DeseqStats(dds_seq, contrast=["Tissue", "Four-cell", "Two-cell"], inference=inference)
stat_step3.summary()
res_step3 = stat_step3.results_df.loc[combined_deg_genes]

# Step D: Day-2 vs 4-cell
stat_step4 = DeseqStats(dds_seq, contrast=["Tissue", "Day-2", "Four-cell"], inference=inference)
stat_step4.summary()
res_step4 = stat_step4.results_df.loc[combined_deg_genes]

# Step E: Day-3 vs Day-2
stat_step5 = DeseqStats(dds_seq, contrast=["Tissue", "Day-3", "Day-2"], inference=inference)
stat_step5.summary()
res_step5 = stat_step5.results_df.loc[combined_deg_genes]

# Step F: Morula vs Day-3
stat_step6 = DeseqStats(dds_seq, contrast=["Tissue", "Morula", "Day-3"], inference=inference)
stat_step6.summary()
res_step6 = stat_step6.results_df.loc[combined_deg_genes]

# Combine sequential fold changes & p-values alongside stage means
seq_summary = stage_means.join(
    res_step1[["log2FoldChange", "padj"]].add_prefix("Zyg_vs_Ooc_")
).join(
    res_step2[["log2FoldChange", "padj"]].add_prefix("2c_vs_Zyg_")
).join(
    res_step3[["log2FoldChange", "padj"]].add_prefix("4c_vs_2c_")
).join(
    res_step4[["log2FoldChange", "padj"]].add_prefix("Day-2_vs_4c_")
).join(
    res_step5[["log2FoldChange", "padj"]].add_prefix("Day-3_vs_Day-2_")
).join(
    res_step6[["log2FoldChange", "padj"]].add_prefix("Morula_vs_Day-3_")
)
seq_summary.to_csv("Sequential_DEG_Trajectories_Summary.csv")

# 1. Check replicate count per developmental stage
print("Replicates per stage:")
print(meta_seq["Tissue"].value_counts())

# 2. Inspect your dataset's median dispersion and baseline expression
dispersions = dds_seq.var["dispersions"]
base_means = dds_seq.layers["normed_counts"].mean(axis=0)

# include nan infront for the print return as was expression values that were including nan by 
# accident - note trusting the zeros in the data as absence of expression as data authors 
# Strict read count thresholds across most samples regardless. 
print(f"\nMedian dispersion (phi): {np.nanmedian(dispersions):.4f}")
print(f"75th percentile dispersion: {np.nanpercentile(dispersions, 75):.4f}")
print(f"Median baseMean expression: {np.nanmedian(base_means):.1f}")
print(f"Median baseMean with NaN: {np.median(base_means):.1f}")

# might want to run to disable the cook outlier so doesnt get NaN, apparently risky as can 
# introduce false positives, but can be useful for some genes that are highly expressed in
# one stage and not in others, so can be useful for some genes that are highly expressed

# Label each gene's fate across the pipeline
conditions = [
    res["baseMean"] == 0,
    res["dispersion"].isna(),
    res["pvalue"].isna(),
    res["padj"].isna(),
    res["padj"] < 0.05
]
choices = [
    "Unexpressed (all zeros)", # discard in R
    "No dispersion (extreme sparsity)", # Maybe keep for R
    "Cook's outlier (single-sample spike)", # Keep for R
    "Filtered by independent filtering (low mean)", # keep for R but know 
    "Significant (padj < 0.05)" #its relecting on insufficinet padj - only padj relaible if < 0.5
]

res["pipeline_status"] = np.select(conditions, choices, default="Tested - Not Significant")

# Export full annotated table to R
res.to_csv("pydeseq2_annotated_full_4R.csv", na_rep="NA")

print("Work completed.")
