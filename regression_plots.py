#Load matplotlib, numpy, and pandas
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import glob
import argparse
import os
import scipy.stats as stats
from scipy.stats import pearsonr

#Read in a user argument specifying the full path to the folder containing output folders
parser = argparse.ArgumentParser(description="Plot regression results")
parser.add_argument('-o', '--output_folder', help="Path to the folder containing output folders")
args = parser.parse_args()

output_folder = args.output_folder

#Get a list of all output folders
output_folders = glob.glob(os.path.join(output_folder, "output_*/"))

#Create an empty dataframe to store the results with columns: Genome_wide_Dstat, No_Int_windows, pop3_to_pop2_windows, pop2_to_pop3_windows, Recip_windows, Prop_uni_int, Prop_recip_int, Recip_over_total_int
results_df = pd.DataFrame(columns=["File_Name", "Genome_wide_Dstat", "No_Int_windows", "pop3_to_pop2_windows", "pop2_to_pop3_windows", "Recip_windows", "Prop_total_int", "Prop_uni_int", "Prop_recip_int", "Recip_over_total_int"])

counter = 0

#Loop through each output folder and plot the regression results
for folder in output_folders:
    print(f"Processing folder: {folder}")

    # Read in the file ending in "windows_with_int_info.csv" inside of the folder
    file_pattern = os.path.join(folder, "*windows_with_int_info.csv")
    files = glob.glob(file_pattern)


    if files:
        df = pd.read_csv(files[0])
        counter+=1
    else:
        print(f"No matching file found in {folder}")
        continue


    # Sum the values in Number_of_ABBA_Sites
    total_abba_sites = df["Number_of_ABBA_Sites"].sum()
    

    # Sum the values in Number_of_BABA_Sites
    total_baba_sites = df["Number_of_BABA_Sites"].sum()
    

    #Calcuate whole-genome D statistic
    d_statistic = (total_abba_sites - total_baba_sites) / (total_abba_sites + total_baba_sites)

    # Count the number of each introgression type
    introgression_counts = df["Introgression_Type"].value_counts()

    #Extract the number of each introgression type
    no_int_windows = introgression_counts.get("No_Int", 0)
    pop3_to_pop2_windows = introgression_counts.get("pop3 to pop2", 0)
    pop2_to_pop3_windows = introgression_counts.get("pop2 to pop3", 0)
    recip_windows = introgression_counts.get("Recip", 0)

    prop_total_int = (pop3_to_pop2_windows + pop2_to_pop3_windows + recip_windows) / len(df)
    prop_uni_int = (pop3_to_pop2_windows + pop2_to_pop3_windows) / len(df)
    prop_recip_int = recip_windows / len(df)
    recip_over_total_int = recip_windows / (pop3_to_pop2_windows + pop2_to_pop3_windows + recip_windows) if (pop3_to_pop2_windows + pop2_to_pop3_windows + recip_windows) > 0 else 0

    #Extract the file name (fix this error)
    file_name = os.path.basename(files[0])


    # Store the results in the dataframe
    results_df.loc[folder] = {
        "File_Name": file_name,
        "Genome_wide_Dstat": d_statistic,
        "No_Int_windows": no_int_windows,
        "pop3_to_pop2_windows": pop3_to_pop2_windows,
        "pop2_to_pop3_windows": pop2_to_pop3_windows,
        "Recip_windows": recip_windows,
        "Prop_total_int": prop_total_int,
        "Prop_uni_int": prop_uni_int,
        "Prop_recip_int": prop_recip_int,
        "Recip_over_total_int": recip_over_total_int
    }


#Print the number of folders processed
print(f"Number of folders processed: {counter}")

#Save the results to a CSV file
results_df.to_csv("regression_results.csv", index=False)

#Create a multi-panel plot with the following subplots: 
#1. Genome-wide D statistic y-axis versus the proportion of total introgression
#2. Genome-wide D statistic y-axis versus the proportion of unidirectional introgression
#3. Genome-wide D statistic y-axis versus the proportion of reciprocal introgression
#4. Genome-wide D statistic y-axis versus the ratio of reciprocal to total introgression

fig, axes = plt.subplots(2, 2, figsize=(10, 10))
axes = axes.flatten()

# First plot
axes[0].scatter(results_df["Prop_total_int"], results_df["Genome_wide_Dstat"])
axes[0].set_xlabel("Proportion of Total Introgression")
axes[0].set_ylabel("Genome-wide D Statistic")
axes[0].set_title("D Statistic vs. Total Introgression")
#add best fit trend line and pearson correlation statistics usinng pearsonr
corr, p_value = pearsonr(results_df["Prop_total_int"], results_df["Genome_wide_Dstat"])
z = np.polyfit(results_df["Prop_total_int"], results_df["Genome_wide_Dstat"], 1)
p = np.poly1d(z)
axes[0].plot(results_df["Prop_total_int"], p(results_df["Prop_total_int"]), "r--")
axes[0].text(0.05, 0.95, f"Correlation: {corr}\nP-value: {p_value}", transform=axes[0].transAxes, verticalalignment="top") 

#Second plot
axes[1].scatter(results_df["Prop_uni_int"], results_df["Genome_wide_Dstat"])
axes[1].set_xlabel("Proportion of Unidirectional Introgression")
axes[1].set_ylabel("Genome-wide D Statistic")
axes[1].set_title("D Statistic vs. Unidirectional Introgression")
#add best fit trend line and pearson correlation statistics 
corr, p_value = pearsonr(results_df["Prop_uni_int"], results_df["Genome_wide_Dstat"])
z = np.polyfit(results_df["Prop_uni_int"], results_df["Genome_wide_Dstat"], 1)
p = np.poly1d(z)
axes[1].plot(results_df["Prop_uni_int"], p(results_df["Prop_uni_int"]), "r--")
axes[1].text(0.05, 0.95, f"Correlation: {corr}\nP-value: {p_value}", transform=axes[1].transAxes, verticalalignment="top")

#Third plot
axes[2].scatter(results_df["Prop_recip_int"], results_df["Genome_wide_Dstat"])
axes[2].set_xlabel("Proportion of Reciprocal Introgression")
axes[2].set_ylabel("Genome-wide D Statistic")
axes[2].set_title("D Statistic vs. Reciprocal Introgression")
#add best fit trend line and pearson correlation statistics
corr, p_value = pearsonr(results_df["Prop_recip_int"], results_df["Genome_wide_Dstat"])
z = np.polyfit(results_df["Prop_recip_int"], results_df["Genome_wide_Dstat"], 1)
p = np.poly1d(z)
axes[2].plot(results_df["Prop_recip_int"], p(results_df["Prop_recip_int"]), "r--")
axes[2].text(0.05, 0.95, f"Correlation: {corr}\nP-value: {p_value}", transform=axes[2].transAxes, verticalalignment="top")

#Fourth plot
axes[3].scatter(results_df["Recip_over_total_int"], results_df["Genome_wide_Dstat"])
axes[3].set_xlabel("Ratio of Reciprocal to Total Introgression")
axes[3].set_ylabel("Genome-wide D Statistic")
axes[3].set_title("D Statistic vs. Reciprocal/Total Ratio")
#add best fit trend line and pearson correlation statistics
corr, p_value = pearsonr(results_df["Recip_over_total_int"], results_df["Genome_wide_Dstat"])
z = np.polyfit(results_df["Recip_over_total_int"], results_df["Genome_wide_Dstat"], 1)
p = np.poly1d(z)
axes[3].plot(results_df["Recip_over_total_int"], p(results_df["Recip_over_total_int"]), "r--")
axes[3].text(0.05, 0.95, f"Correlation: {corr}\nP-value: {p_value}", transform=axes[3].transAxes, verticalalignment="top")

plt.tight_layout()
plt.show()

#Save the figure as pdf
plt.savefig("regression_plots.pdf")