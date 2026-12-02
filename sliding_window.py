# import modules
import os
import argparse
import pandas as pd
from Bio import SeqIO
from Bio import Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import re
import sys
from io import StringIO

# Debug print of command-line arguments for troubleshooting
print('Arguments: ', str(sys.argv))

#################################
# Parse Command-Line Arguments
#################################

parser = argparse.ArgumentParser(description="Sliding window analysis")

parser.add_argument('-j', '--job_name', type=str, required=True, help='Unique job name for this run')
parser.add_argument('-w', '--win_len', type=int, required=False, default=10000, help='Window length for sliding window analysis')
parser.add_argument('-o', '--outgroup', type=str, required=False, default='Outgroup', help='Name of the outgroup')
parser.add_argument('-1', '--P1', type=str, required=False, default='Pop1', help='Name of species P1')
parser.add_argument('-2', '--P2', type=str, required=False, default='Pop2', help='Name of species P2')
parser.add_argument('-3', '--P3', type=str, required=False, default='Pop3', help='Name of species P3')

args = parser.parse_args()
job_name = args.job_name
win_len = args.win_len
outgroup = args.outgroup
P1 = args.P1
P2 = args.P2
P3 = args.P3

#########################################
# Set Up File Paths and Data Structures
#########################################

output_folder = f"output_{job_name}"
seq_file = os.path.join(output_folder, f"{job_name}.fa")

print(f"Analyzing the fasta file located at: {seq_file}\n")

col1 = 'Window_Number'
col2 = 'Window_Start_Site'
col3 = 'Window_Stop_Site'
col4 = 'Number_of_ABBA_Sites'
col5 = 'Number_of_BABA_Sites'
col6 = 'Number_of_AABB_Sites'
col7 = 'D_Statistic'
col8 = 'NJ_Tree_Newick'
col9 = 'NJ_Topology'
col10 = 'NJ_Node_Depth'

df = pd.DataFrame(columns=[col1, col2, col3, col4, col5, col6, col7, col8, col9, col10])

r1 = re.compile(P1)
r2 = re.compile(P2)
r3 = re.compile(P3)
rO = re.compile(outgroup)

print("Created dataframe with the following column names:")
print(df)

####################################
# Read Sequence Data and Alignment
####################################

sequence_data = SeqIO.to_dict(SeqIO.parse(seq_file, 'fasta'))

num_sequences = len(sequence_data)
print(f"Number of sequences:{num_sequences}")

num_sites = len(next(iter(sequence_data.values())).seq)
print(f"Number of sites:{num_sites}")

n_windows = num_sites // args.win_len
print(f"Number of windows:{n_windows}")

keys = list(sequence_data.keys())

print(f"Sequence IDs {keys}")

P1 = next(filter(r1.match, keys))
P2 = next(filter(r2.match, keys))
P3 = next(filter(r3.match, keys))
O = next(filter(rO.match, keys))

print("P1:", P1)
print("P2:", P2)
print("P3:", P3)
print("O:", O)

################################
# Sliding Window Analysis Loop
################################

print("Starting sliding window analysis...\n")

for j in range(n_windows):

    if j % 100 == 0:
        print(f"Finished {j} windows...")

    start = j * win_len
    stop = start + win_len

    ABBA = 0
    BABA = 0
    AABB = 0
    AAAA = 0

    ################################
    # Count ABBA/BABA/AABB patterns
    ################################

    for i in range(start, stop):

        if (
            sequence_data[P1][i] == "-" or
            sequence_data[P2][i] == "-" or
            sequence_data[P3][i] == "-" or
            sequence_data[O][i] == "-"
        ):
            pass

        elif sequence_data[P1][i] == sequence_data[P2][i] == sequence_data[P3][i] == sequence_data[O][i]:
            AAAA += 1

        elif sequence_data[O][i] == sequence_data[P1][i] and sequence_data[P2][i] == sequence_data[P3][i]:
            ABBA += 1

        elif sequence_data[O][i] == sequence_data[P2][i] and sequence_data[P1][i] == sequence_data[P3][i]:
            BABA += 1

        elif sequence_data[O][i] == sequence_data[P3][i] and sequence_data[P1][i] == sequence_data[P2][i]:
            AABB += 1

    if ABBA + BABA > 0:
        D = (ABBA - BABA) / (ABBA + BABA)
    else:
        D = 0

    ################################
    # Infer NJ tree for this window
    ################################

    taxa = [P1, P2, P3, O]
    records = []

    for taxon in taxa:
        window_seq = str(sequence_data[taxon].seq[start:stop])

        records.append(
            SeqRecord(
                Seq(window_seq),
                id=taxon,
                name=taxon,
                description=""
            )
        )

    try:
        aln = MultipleSeqAlignment(records)

        calculator = DistanceCalculator("identity")
        dm = calculator.get_distance(aln)

        constructor = DistanceTreeConstructor()
        temp_tree = constructor.nj(dm)

        ################################
        # Store NJ tree as Newick string
        ################################

        handle = StringIO()
        Phylo.write(temp_tree, handle, "newick")
        nj_newick = handle.getvalue().strip()

        ################################
        # Root with outgroup and classify topology
        ################################

        temp_tree.root_with_outgroup({"name": O})
        all_terminal_branches = temp_tree.get_terminals()

        P1_temp = None
        P2_temp = None
        P3_temp = None
        out_temp = None

        P1_bl_temp = None
        P2_bl_temp = None
        P3_bl_temp = None

        for t in all_terminal_branches:
            if t.name == P1:
                P1_temp = t
                P1_bl_temp = t.branch_length
            elif t.name == P2:
                P2_temp = t
                P2_bl_temp = t.branch_length
            elif t.name == P3:
                P3_temp = t
                P3_bl_temp = t.branch_length
            elif t.name == O:
                out_temp = t

        P1_and_P2 = [P1_temp, P2_temp]
        P1_and_P3 = [P1_temp, P3_temp]
        P2_and_P3 = [P2_temp, P3_temp]

        if bool(temp_tree.is_monophyletic(P1_and_P2)):
            topo_str = "12top"
            node_depth = P1_bl_temp + P2_bl_temp

        elif bool(temp_tree.is_monophyletic(P1_and_P3)):
            topo_str = "13top"
            node_depth = P1_bl_temp + P3_bl_temp

        elif bool(temp_tree.is_monophyletic(P2_and_P3)):
            topo_str = "23top"
            node_depth = P2_bl_temp + P3_bl_temp

        else:
            topo_str = "Unknown"
            node_depth = "Unknown"

    except Exception as e:
        nj_newick = "NA"
        topo_str = "Unknown"
        node_depth = "Unknown"

    ################################
    # Save results for this window
    ################################

    df.loc[j] = [
        j + 1,
        start + 1,
        stop,
        ABBA,
        BABA,
        AABB,
        D,
        nj_newick,
        topo_str,
        node_depth
    ]

print("Column names:", df.columns)

########################################
# Check for Sufficient Variable Sites
########################################

if df['Number_of_AABB_Sites'].median() < 10:
    print("ERROR: Detected low # of variable sites in sequences. Revise parameters used in Int_sim.py and/or sliding_window.py. Stopping...")
    sys.exit(1)

###############################################
# Save Results to CSV
###############################################

print("Saving windows df to the csv file.")

output_file = os.path.join(output_folder, f"{job_name}_windows_with_d_stat.csv")
df.to_csv(output_file, index=False)