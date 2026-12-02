#!/usr/bin/env python

import os
import re
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


### EXAMPLE USAGE
# python plot_param_scan.py -i Quant_results_log.tsv -o param_scan


parser = argparse.ArgumentParser(description="Plot parameter scan results")
parser.add_argument("-i", "--input", type=str, default="Quant_results_log.tsv",
                    help="Input TSV results file")
parser.add_argument("-o", "--output_prefix", type=str, default="param_scan",
                    help="Output file prefix")
args = parser.parse_args()

df = pd.read_csv(args.input, sep="\t")

# Extract job type, parameter values, and replicate from Job_name
# Example: bidi_15_15_30_rep4
parsed = df["Job_name"].str.extract(
    r"^(?P<Job_Type>bidi|uni32|uni23)_(?P<num1>\d+)_(?P<num2>\d+)_(?P<num3>\d+)_rep(?P<Rep>\d+)$"
)

df = pd.concat([df, parsed], axis=1)

# change the column names of num1, num2, and num3 to prop32, prop23, and prop_total
# then derive cumulative_introgression_prop from prop_total
df = df.rename(columns={
    "num1": "prop32",
    "num2": "prop23",
    "num3": "prop_total",
})

# Convert extracted values to numeric
df["prop_total"] = df["prop_total"].astype(float)
df["cumulative_introgression_prop"] = df["prop_total"]
df["Rep"] = df["Rep"].astype(int)
df["Genome_wide_d_stat"] = pd.to_numeric(df["Genome_wide_d_stat"], errors="coerce")

# Determine number of replicates (supports names like rep01, rep1, up to rep10)
if df["Rep"].notna().any():
    n_reps = int(df["Rep"].max())
else:
    n_reps = 1

df["No_Int"]=np.nan
df["pop3_to_pop2"]=np.nan
df["pop2_to_pop3"]=np.nan
df["Recip"]=np.nan
df["Recip_prop_of_total_introgression"]=np.nan

#Read in the files based on the job name
for index, row in df.iterrows():
    job_name = row["Job_name"]
    
    file_path = f"output_{job_name}/{job_name}_windows_with_int_info.csv"
    if os.path.exists(file_path):
        df_windows = pd.read_csv(file_path)
        #Get the proportions of introgression types in "Introgression_Type". 
        introgression_counts = df_windows["Introgression_Type"].value_counts()
        df.at[index, "No_Int"] = introgression_counts.get("No_Int", 0) / len(df_windows)
        df.at[index, "pop3_to_pop2"] = introgression_counts.get("pop3 to pop2", 0) / len(df_windows)
        df.at[index, "pop2_to_pop3"] = introgression_counts.get("pop2 to pop3", 0) / len(df_windows)
        df.at[index, "Recip"] = introgression_counts.get("Recip", 0) / len(df_windows)
        #Calculate the proportion of reciprocal introgression relative to the total introgression
        df.at[index, "Recip_prop_of_total_introgression"] = df.at[index, "Recip"] / (df.at[index, "pop3_to_pop2"] + df.at[index, "pop2_to_pop3"] + df.at[index, "Recip"])

# Drop rows that failed parsing or have missing D-stat
df = df.dropna(subset=["Job_Type", "cumulative_introgression_prop", "Genome_wide_d_stat", "No_Int", "pop3_to_pop2", "pop2_to_pop3", "Recip", "Recip_prop_of_total_introgression"])

# Make one plot per job type
job_types = ["bidi", "uni32", "uni23"]

for job_type in job_types:

    temp_df = df[df["Job_Type"] == job_type].copy()

    if temp_df.empty:
        print(f"No rows found for {job_type}; skipping.")
        continue

    # Add small jitter based on replicate number
    jitter_width = 0.8
    jitter_positions = np.linspace(-jitter_width / 2, jitter_width / 2, n_reps)
    temp_df["x_jitter"] = (
        temp_df["cumulative_introgression_prop"] +
        jitter_positions[temp_df["Rep"] - 1]
    )

    fig, ax = plt.subplots(figsize=(6, 4))

    ax.scatter(
        temp_df["x_jitter"],
        temp_df["Genome_wide_d_stat"],
        s=45,
        alpha=0.8
    )

    # Add mean line across replicates
    mean_df = (
        temp_df
        .groupby("cumulative_introgression_prop", as_index=False)["Genome_wide_d_stat"]
        .mean()
        .sort_values("cumulative_introgression_prop")
    )

    ax.plot(
        mean_df["cumulative_introgression_prop"],
        mean_df["Genome_wide_d_stat"],
        linestyle="-",
        color="red",
        linewidth=1.5,
        label="Mean"
    )

    ax.axhline(0, linestyle="--", linewidth=1)

    # Manually set y-limits
    ax.set_ylim(-0.1, 1)
    ax.set_title(f"{job_type}: parameter scan")
    ax.set_xlabel("Cumulative introgression proportion")
    ax.set_ylabel("Genome-wide D statistic")
    ax.set_xticks(sorted(temp_df["cumulative_introgression_prop"].unique()))
    ax.legend()

    plt.tight_layout()

    out_file = f"{args.output_prefix}_{job_type}_genome_wide_d.pdf"
    plt.savefig(out_file)
    plt.close()

    print(f"Saved {out_file}")

# Make a seperate plot for job_type=bidi
# Color the points by the Recip value

bidi_df = df[df["Job_Type"] == "bidi"].copy()
if not bidi_df.empty:
    # Add small jitter based on replicate number (same scheme as other plots)
    jitter_width = 0.8
    jitter_positions = np.linspace(-jitter_width / 2, jitter_width / 2, n_reps)
    bidi_df["x_jitter"] = (
        bidi_df["cumulative_introgression_prop"] +
        jitter_positions[bidi_df["Rep"] - 1]
    )

    fig, ax = plt.subplots(figsize=(6, 4))
    # Rescale colorbar to data range for Recip
    recip_min = bidi_df["Recip_prop_of_total_introgression"].min(skipna=True)
    recip_max = bidi_df["Recip_prop_of_total_introgression"].max(skipna=True)
    if recip_min == recip_max:
        if recip_max > 0:
            recip_min = 0.0
        else:
            recip_max = recip_min + 1e-6

    sc = ax.scatter(
        bidi_df["x_jitter"],
        bidi_df["Genome_wide_d_stat"],
        c=bidi_df["Recip_prop_of_total_introgression"],
        cmap="viridis",
        vmin=recip_min,
        vmax=recip_max,
        s=45,
        alpha=0.8,
        edgecolors="k",
    )
    mean_df = (
        bidi_df
        .groupby("cumulative_introgression_prop", as_index=False)["Genome_wide_d_stat"]
        .mean()
        .sort_values("cumulative_introgression_prop")
    )
    ax.plot(
        mean_df["cumulative_introgression_prop"],
        mean_df["Genome_wide_d_stat"],
        linestyle="-",
        color="red",
        linewidth=1.5,
        label="Mean"
    )
    # Manually set y-limits
    ax.set_ylim(-0.1, 1)
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.set_title("bidi: parameter scan")
    ax.set_xlabel("Cumulative introgression proportion")
    ax.set_ylabel("Genome-wide D statistic")
    ax.set_xticks(sorted(bidi_df["cumulative_introgression_prop"].unique()))
    ax.legend()
    # Add colorbar for Recip proportion
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Proportion of introgression that is reciprocal")
    plt.tight_layout()
    out_file = f"{args.output_prefix}_bidi_genome_wide_d_w_colorbar.pdf"
    plt.savefig(out_file)
    plt.close()
    print(f"Saved {out_file}")


# Make a plot of Recip for the bidi job type only
bidi_df = df[df["Job_Type"] == "bidi"].copy()
if not bidi_df.empty:
    # Ensure jitter exists here as well
    jitter_width = 0.8
    jitter_positions = np.linspace(-jitter_width / 2, jitter_width / 2, n_reps)
    bidi_df["x_jitter"] = (
        bidi_df["cumulative_introgression_prop"] +
        jitter_positions[bidi_df["Rep"] - 1]
    )

    fig, ax = plt.subplots(figsize=(6, 4))
    # Rescale colorbar to data range for Recip
    recip_min = bidi_df["Recip_prop_of_total_introgression"].min(skipna=True)
    recip_max = bidi_df["Recip_prop_of_total_introgression"].max(skipna=True)
    if recip_min == recip_max:
        if recip_max > 0:
            recip_min = 0.0
        else:
            recip_max = recip_min + 1e-6

    sc = ax.scatter(
        bidi_df["x_jitter"],
        bidi_df["Recip"],
        c=bidi_df["Recip_prop_of_total_introgression"],
        cmap="viridis",
        vmin=recip_min,
        vmax=recip_max,
        s=45,
        alpha=0.8,
        edgecolors="k",
    )
    mean_df = (
        bidi_df
        .groupby("cumulative_introgression_prop", as_index=False)["Recip"]
        .mean()
        .sort_values("cumulative_introgression_prop")
    )
    ax.plot(
        mean_df["cumulative_introgression_prop"],
        mean_df["Recip"],
        linestyle="-",
        color="red",
        linewidth=1.5,
        label="Mean"
    )
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.set_title("bidi: parameter scan")
    ax.set_xlabel("Cumulative introgression proportion")
    ax.set_ylabel("Proportion of Recip introgression")
    ax.set_xticks(sorted(bidi_df["cumulative_introgression_prop"].unique()))
    ax.legend()
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Proportion of introgression that is reciprocal")
    plt.tight_layout()
    out_file = f"{args.output_prefix}_bidi_recip_proportion_w_colorbar.pdf"
    plt.savefig(out_file)
    plt.close()
    print(f"Saved {out_file}")



# Make stacked bar chart of introgression types
introgression_types = ["No_Int", "pop3_to_pop2", "pop2_to_pop3", "Recip"]
# define colors for each introgression type
type_colors = {
    "No_Int": "red",
    "pop3_to_pop2": "blue",
    "pop2_to_pop3": "yellow",
    "Recip": "green",
}

introgression_df = bidi_df[["cumulative_introgression_prop", "Rep"] + introgression_types].copy()
introgression_df = introgression_df.sort_values(["cumulative_introgression_prop", "Rep"], ignore_index=True)

fig, ax = plt.subplots(figsize=(8, 4))
x_pos = np.arange(len(introgression_df))
# make bars thinner
bar_width = 0.2
bottom = np.zeros(len(introgression_df))

for introgression_type in introgression_types:
    color = type_colors.get(introgression_type, None)
    ax.bar(x_pos, introgression_df[introgression_type], label=introgression_type, bottom=bottom, width=bar_width, color=color)
    bottom += introgression_df[introgression_type].values

ax.set_xticks(x_pos)
x_labels = [f"prop={row['cumulative_introgression_prop']}, rep={row['Rep']}" 
            for _, row in introgression_df.iterrows()]
ax.set_xticklabels(x_labels, rotation=45, ha='right')
ax.set_title("bidi: parameter scan")
ax.set_xlabel("Cumulative introgression proportion and replicate")
ax.set_ylabel("Proportion of introgression")
ax.legend()
plt.tight_layout()
out_file = f"{args.output_prefix}_bidi_introgression_types_stackedbar.pdf"
plt.savefig(out_file)
plt.close()
print(f"Saved {out_file}")



#Write the full dataframe data (with added columns) to a tsv file  
df.to_csv(f"{args.output_prefix}_param_scan_full.tsv", sep="\t", index=False)
print(f"Saved {args.output_prefix}_param_scan_full.tsv")

