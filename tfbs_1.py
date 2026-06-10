# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - TSV file containing the output produced by FIMO when searching for motifs
        NOTE: all columns except the list of motif names are assumed to be those produced by the FIMO standard output. There are two alternatives
            columns for motif ID ('motif_id' and 'motif_alt_id') in the FIMO standard output; the choice has been left to the user.
    - an option to output the TSV FIMO output as a CSV file
    - the significance level (q-value) to filter the results by
        NOTE: matches with higher OR EQUAL q-values will be ignored
    - location and name of the output file
        NOTE: the date and '- CSV Results Table' / '- Counts Table' will be added to the FIMO output (if requested) and filtered 
            results respectively
To change inputs, see USER INPUTS section.

Then:
    - filters all results by the significance value given
    - counts the number of matches for each motif in each sequence
    - optionally, converts the FIMO output file to CSV format
    
Outputs:
    - optionally, a CSV table with the full FIMO output
        This is a CSV version of the TSV table provided.
    - a CSV file containing the number of significant matches found for each motif in each sequence in the FIMO search

"""

# IMPORTS

from datetime import datetime
import os
import pandas as pd
import re

#==============================================================================
# USER INPUTS

# filepath (without filename) for TSV file produced by FIMO when searching for motifs
results_filepath = r''
# filename of TSV file produced by FIMO when searching for motifs
results_filename = ''
# name of column containing the names of the transcription factor motifs; motifs with the same name will be collated
motif_col = '' 

# provide the table from FIMO as a CSV file? True/False
print_csv = True

# significance level for q-value (higher OR EQUAL q-values will be ignored)
q_threshold = 0.05

# filepath of folder to put output file(s)
print_folder = r''
# filename of output file; date and will be added to end
# '- CSV Results Table' / '- Counts Table' will be added to the FIMO output (if requested) and filtered results 
#   respectively
print_basename = ''

#==============================================================================
# READ IN TSV FILE
# read table into dataframe and print as CSV if requested

results_file = os.path.join(results_filepath, results_filename)
results_df = pd.read_csv(results_file, sep='\t')

# remove the last three lines, which are the FIMO footer
if (results_df.loc[(len(results_df)-3), 'motif_id']).startswith('# FIMO'):
    
    results_df.drop(results_df.tail(3).index, inplace=True)

#==============================================================================
# FILTER OUT UNWANTED VALUES

validresults_df = results_df[results_df['q-value'] < q_threshold]

#==============================================================================
# GET COUNT OF SITES FOUND PER SPECIES

# create final dataframe with counts
sequence_list = []
motif_list = []
count_list = []

# go through and for each motif, 

for m in validresults_df[motif_col].unique():

    motif_df = validresults_df[validresults_df[motif_col]==m]    

    for n in motif_df['sequence_name'].unique():
        
        tocount_df = motif_df[motif_df['sequence_name']==n]

        # count up the values and add to the dataframe    
        sequence_list.append(n)
        motif_list.append(m)
        count_list.append(len(tocount_df))

counts_dict = {'sequence_name':sequence_list, 'Motif':motif_list, 'count':count_list}
counts_df = pd.DataFrame(counts_dict)

#==============================================================================
# PRINT DATAFRAME (AND CSV FILE)

if print_csv == False:
    
    csv_name = print_basename + ' ' + datetime.now().strftime('%y%m%d') + ' - CSV Results Table.csv'
    print_counts = print_basename + ' ' + datetime.now().strftime('%y%m%d') + ' - Counts Table.csv'
    results_df.to_csv(os.path.join(print_folder, csv_name))

else:
    print_counts = print_basename + ' ' + datetime.now().strftime('%y%m%d') + ' - Counts Table.csv'

counts_df.to_csv(os.path.join(print_folder, print_counts))














