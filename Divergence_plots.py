import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import sys

parser = argparse.ArgumentParser(description="Create violin plots for a given job name")
parser.add_argument("-j", "--job_name", type=str, required=True, help="Unique job name for this run")
args = parser.parse_args()
job_name = args.job_name

input_file_path = f"output_{job_name}/{job_name}_windows_with_int_info.csv"
df = pd.read_csv(input_file_path)


def overlay_jittered_points(ax, data, x_col="Group", y_col="NJ_Node_Depth", jitter=0.15):
    categories = list(pd.unique(data[x_col]))
    category_positions = {category: i for i, category in enumerate(categories)}

    for category in categories:
        subset = data[data[x_col] == category]
        if subset.empty:
            continue

        x_positions = np.full(len(subset), category_positions[category], dtype=float)
        x_positions += np.random.uniform(-jitter, jitter, size=len(subset))

        if "Introgression_Type" in subset.columns:
            colors = subset["Introgression_Type"].map(
                lambda value: "red" if value == "No_Int" else "green" if value == "Recip" else "black"
            ).tolist()
        else:
            colors = ["black"] * len(subset)

        ax.scatter(
            x_positions,
            subset[y_col],
            c=colors,
            s=20,
            alpha=0.35,
            edgecolors="none",
            zorder=3,
        )


plot_specs = [
    ("No_Int_12top", "No_Int", "12top"),
    ("No_Int_13top", "No_Int", "13top"),
    ("Recip_13top", "Recip", "13top"),
]

frames = []
for label, introgression_type, topology in plot_specs:
    subset = df[(df["Introgression_Type"] == introgression_type) & (df["NJ_Topology"] == topology)]
    if not subset.empty:
        frames.append(subset[["NJ_Node_Depth", "Introgression_Type"]].assign(Group=label))

if not frames:
    raise ValueError("No rows matched the requested violin plot groups.")

plot_df = pd.concat(frames, ignore_index=True)

sns.set_theme(style="whitegrid")
fig, ax = plt.subplots(figsize=(8, 5))
sns.violinplot(data=plot_df, x="Group", y="NJ_Node_Depth", inner="quartile", cut=0, ax=ax)
overlay_jittered_points(ax, plot_df)
ax.set_title(f"NJ node depth distributions for {job_name}")
ax.set_xlabel("Group")
ax.set_ylabel("NJ_Node_Depth")
ax.tick_params(axis="x", rotation=15)

output_plot_path = f"output_{job_name}/{job_name}_nj_node_depth_violin.pdf"
plt.tight_layout()
plt.savefig(output_plot_path, dpi=300)
print(f"Created plot: {output_plot_path}")
plt.close(fig)

# Second violin plot: compare all rows with 12top vs all rows with 13top
comparison_df = pd.concat(
    [
        df[df["NJ_Topology"] == "12top"][["NJ_Node_Depth", "Introgression_Type"]].assign(Group="12top"),
        df[df["NJ_Topology"] == "13top"][["NJ_Node_Depth", "Introgression_Type"]].assign(Group="13top"),
    ],
    ignore_index=True,
)

fig, ax = plt.subplots(figsize=(8, 5))
sns.violinplot(data=comparison_df, x="Group", y="NJ_Node_Depth", inner="quartile", cut=0, ax=ax)
overlay_jittered_points(ax, comparison_df)
ax.set_title(f"NJ node depth by topology for {job_name}")
ax.set_xlabel("Topology")
ax.set_ylabel("NJ_Node_Depth")
ax.tick_params(axis="x", rotation=15)

comparison_output_path = f"output_{job_name}/{job_name}_topology_violin.pdf"
plt.tight_layout()
plt.savefig(comparison_output_path, dpi=300)
print(f"Created plot: {comparison_output_path}")
plt.close(fig)

# Nine-violin plot: all combinations of topology and introgression type, grouped by topology
introgression_types = ["No_Int", "pop2 to pop3", "pop3 to pop2", "Recip"]
topologies = ["12top", "23top", "13top"]

plot_rows = []
for topology in topologies:
    for introgression_type in introgression_types:
        subset = df[(df["NJ_Topology"] == topology) & (df["Introgression_Type"] == introgression_type)]
        if not subset.empty:
            display_introgression_type = (
                "Unidirectional"
                if introgression_type in {"pop2 to pop3", "pop3 to pop2"}
                else introgression_type
            )
            plot_rows.append(
                subset[["NJ_Node_Depth", "Introgression_Type"]].assign(Group=f"{topology}_{display_introgression_type}")
            )

if plot_rows:
    nine_violin_df = pd.concat(plot_rows, ignore_index=True)
    group_counts = nine_violin_df.groupby("Group").size()
    print("Nine-violin group counts:")
    for group_name, count in group_counts.items():
        print(f"{group_name}: {count}")

    fig, ax = plt.subplots(figsize=(12, 6))
    sns.violinplot(data=nine_violin_df, x="Group", y="NJ_Node_Depth", inner="quartile", cut=0, ax=ax)
    overlay_jittered_points(ax, nine_violin_df)
    ax.set_title(f"NJ node depth by topology and introgression type for {job_name}")
    ax.set_xlabel("Topology + Introgression Type")
    ax.set_ylabel("NJ_Node_Depth")
    ax.tick_params(axis="x", rotation=45)

    nine_violin_output_path = f"output_{job_name}/{job_name}_nine_violin.pdf"
    plt.tight_layout()
    plt.savefig(nine_violin_output_path, dpi=300)
    print(f"Created plot: {nine_violin_output_path}")
    plt.close(fig)

###Threshold test and power analysis

metrics_df = pd.DataFrame(columns=[
    "12top_percentile",
    "node_depth_threshold",
    "tp",
    "fp",
    "tn",
    "fn",
    "Precision",
    "Recall",
    "FPR",
    "tp_full",
    "fp_full",
    "tn_full",
    "fn_full",
    "Precision_full",
    "Recall_full",
    "FPR_full",
])

metrics_df = pd.concat(
    [metrics_df, pd.DataFrame({"12top_percentile": list(range(5, 101, 5))})],
    ignore_index=True,
)

for index, row in metrics_df.iterrows():
    percentile_value = row["12top_percentile"]
    if pd.isna(percentile_value):
        continue

    node_depth_values = df.loc[df["NJ_Topology"] == "12top", "NJ_Node_Depth"].tolist()
    node_depth_threshold = pd.Series(node_depth_values).quantile(percentile_value / 100)
    metrics_df.at[index, "node_depth_threshold"] = node_depth_threshold

    baba_top_df = df.loc[df["NJ_Topology"] == "13top"].copy()
    baba_top_df["Recip_predict"] = baba_top_df["NJ_Node_Depth"] < node_depth_threshold

    tp = ((baba_top_df["Introgression_Type"] == "Recip") & (baba_top_df["Recip_predict"] == True)).sum()
    fp = ((baba_top_df["Introgression_Type"] != "Recip") & (baba_top_df["Recip_predict"] == True)).sum()
    tn = ((baba_top_df["Introgression_Type"] != "Recip") & (baba_top_df["Recip_predict"] == False)).sum()
    fn = ((baba_top_df["Introgression_Type"] == "Recip") & (baba_top_df["Recip_predict"] == False)).sum()

    metrics_df.at[index, "tp"] = tp
    metrics_df.at[index, "fp"] = fp
    metrics_df.at[index, "tn"] = tn
    metrics_df.at[index, "fn"] = fn

    precision = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    recall = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    fpr = fp / (fp + tn) if (fp + tn) > 0 else float("nan")

    metrics_df.at[index, "Precision"] = precision
    metrics_df.at[index, "Recall"] = recall
    metrics_df.at[index, "FPR"] = fpr

    full_df = df.copy()
    full_df["Recip_predic"] = (full_df["NJ_Topology"] == "13top") & (full_df["NJ_Node_Depth"] < node_depth_threshold)

    tp_full = ((full_df["Introgression_Type"] == "Recip") & (full_df["Recip_predic"] == True)).sum()
    fp_full = ((full_df["Introgression_Type"] != "Recip") & (full_df["Recip_predic"] == True)).sum()
    tn_full = ((full_df["Introgression_Type"] != "Recip") & (full_df["Recip_predic"] == False)).sum()
    fn_full = ((full_df["Introgression_Type"] == "Recip") & (full_df["Recip_predic"] == False)).sum()

    metrics_df.at[index, "tp_full"] = tp_full
    metrics_df.at[index, "fp_full"] = fp_full
    metrics_df.at[index, "tn_full"] = tn_full
    metrics_df.at[index, "fn_full"] = fn_full

    precision_full = tp_full / (tp_full + fp_full) if (tp_full + fp_full) > 0 else float("nan")
    recall_full = tp_full / (tp_full + fn_full) if (tp_full + fn_full) > 0 else float("nan")
    fpr_full = fp_full / (fp_full + tn_full) if (fp_full + tn_full) > 0 else float("nan")

    metrics_df.at[index, "Precision_full"] = precision_full
    metrics_df.at[index, "Recall_full"] = recall_full
    metrics_df.at[index, "FPR_full"] = fpr_full

print(metrics_df)

metrics_output_path = f"output_{job_name}/{job_name}_threshold_power_analysis.csv"
metrics_df.to_csv(metrics_output_path, index=False)
print(f"Created metrics table: {metrics_output_path}")

for metric_name in ["Precision", "Recall", "FPR"]:
    fig, ax = plt.subplots(figsize=(10.0, 4.0))

    #Plot values from full dataset
    metric_name_full = metric_name+"_full"

    ax.plot(
        metrics_df["12top_percentile"],
        metrics_df[metric_name_full],
        marker="o",
        linestyle="-",
        color='gray',
        linewidth=1.5,
        markersize=6,
    )
    
    ax.plot(
        metrics_df["12top_percentile"],
        metrics_df[metric_name],
        marker="o",
        linestyle="-",
        color='black',
        linewidth=1.5,
        markersize=6,
    )

    ax.set_title(f"{metric_name} vs 12top percentile for {job_name}")
    ax.set_xlabel("12top_percentile")
    ax.set_ylabel(metric_name)
    ax.set_xlim(0, 100)
    ax.grid(True, alpha=0.3)

    output_metric_path = f"output_{job_name}/{job_name}_{metric_name.lower()}_vs_percentile.pdf"
    plt.tight_layout()
    plt.savefig(output_metric_path, dpi=300)
    print(f"Created plot: {output_metric_path}")
    plt.close(fig)