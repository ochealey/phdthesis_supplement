# -*- coding: utf-8 -*-
"""

@author: Olivia Healey

Takes as input:
    - CSV file containing counts of transcription factor binding site (TFBS) motifs in a set of sequences, with columns including:
        - the name of each motif
        - the name of the sequence it was found in
        - the number of binding sites found for that motif in that sequence
        NOTE: this format is produced by the 'tfbs_1' program
    - XLSX file containing a dataframe of species information with columns including:
        - a list of all species names
        - whether the species shows ketocarotenoid-based red colouration
        - the phylogenetic groups (e.g. order, family) of all species
            NOTE: a column must be provided for the phylogenetic groups, but can be left blank unless filtering by phylogenetic groups
    - list of the value(s) to treat as 'positive' colouration scores, i.e. scores indicating that the species shows ketocarotenoid-based
        red colouration
        This could be 'yes', a list of tissue types in which colouration was found (with 'none' the negative score) etc
        NOTE: values given must exactly match the full cell to be recognised
    - optionally, a list of groups (e.g. families, orders) to include
        Only the chosen groups will be included in the analysis.
        NOTE: all groups that do not match the full cell exactly will be excluded.
        NOTE: set as 'ignore' to ignore
    - optionally, CSV or XLSX file containing sequences that are expected to be homologous with the following structure:
        - each column is a list of sequences that are expected to be homologous. Every sequence in a given column is homologous with 
            every other sequence in the column.
        - no columns should have headers
        - the columns do not have to be the same length
        NOTE: ALL sequences in this list will be filtered out, even if only one member of each column appears in the file of motif counts
        NOTE: set filename as 'ignore' to ignore - in this case, all sequences will be included
    - an option to include graphs for a given set of (or all) TFBS motifs
        Strip plots comparing counts in species with and without positive colour scores (i.e. red vs non-red species) will be given
            separately for each motif.
            NOTE: these will not be saved but opened in the Python figure viewer
    - an option to merge counts from insertions from the same species together
        For each motif, the counts from sequences from the same species will be added together.
    - an option to provide an updated version of the XLSX database of TFBS motif counts, filtered for phylogenetic groups (if requested) 
        and with information on colouration added
        NOTE: this is primarily intended for diagnostic (e.g. debugging) purposes
    - location and name of the output file
        NOTE: the date will be added; '- TFBS Dataframe' will be added to the database if requested
To change inputs, see USER INPUTS section.

Then:
    - removes homologous sequences (if information on them is provided)
    - filters by phylogenetic group if requested
    - combines sequences from the same species together if requested
    - for each motif, calculates: 
        - the total numbers of sequences with positive (red) and negative (non-red) colour scores that it was found in 
        - the total numbers of sequences with positive (red) and negative (non-red) colour scores that it was NOT found in 
        - the percentage of sequences with positive colour scores that it was found in (compared to the total number of species it was 
            found in)
    - where requested, provides strip plots of motif counts in sequences with positive vs negative colour scores
    
Outputs:
    - optionally, an XLSX table with counts of each TFBS motifs by sequence, filtered for phylogenetic group if requested and with 
        colouration scores added
        NOTE: the colouration scores will be given as 'yes' or 'no'
    - optionally, strip plots of motif counts from positive vs negative colour scores
        NOTE: the colouration scores will be given as 'yes' or 'no'
        NOTE: these will be opened in the Python figure viewer, but will not be saved
    - an XLSX file containing the following information:
        - a list of all TFBS motifs (after filtering)
        - the total number of all, red (positive colour score) and non-red (negative colour score) sequences in which binding sites 
            were found for each motif
        - the percentage of sequences in which binding sites were found for each motif that were red (compared to the total number 
            of sequences it was found in)
        - for each motif, a contingency table of the form [[<# red species with binding site>, <# non-red species with binding site>], 
                                                           [<# red species without binding site>, <# non-red species without binding site>]]

"""

#==============================================================================
# IMPORTS

from datetime import datetime
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd
import re
import seaborn as sns

#==============================================================================
#==============================================================================
# FUNCTIONS
#==============================================================================
# detects whether a file is CSV or Excel, reads it in and returns it
# expects:
    # a separate folder name and file name
    # a sheet name (optional)
def readCsvOrExcel(folder_to_open, file_to_open, sheet_to_open='n/a'):
    
    # get the filepath
    filepath_to_open = os.path.join(folder_to_open, file_to_open)
    
    # detect the file type and read it in
    extension = os.path.splitext(filepath_to_open)[1]
    
    if extension == '.csv':
        opened_df = pd.read_csv(filepath_to_open, header = None)
    
    elif extension == '.xlsx':
        
        # get sheet name if given
        if sheet_to_open == 'n/a': opened_df = pd.read_excel(filepath_to_open)    
        else: opened_df = pd.read_excel(filepath_to_open, sheet_to_open)
        
#        opened_df.set_index('Query', inplace=True)

    return(opened_df)

#==============================================================================
#==============================================================================
# USER INPUTS

# filepath (without filename) for CSV file containing counts of TFBS motifs for each sequence
tfbs_filepath = r''
# filename for CSV file containing counts of TFBS motifs for each sequence
tfbs_filename = ''
# name of column containing the motif names
tfbs_col = ''
# name of column containing the sequence names
seq_col = ''
# name of column containing the counts (i.e. how many matches there were for each motif-sequence combination)
count_col = ''

# filepath (without filename) for XLSX file containing species information
info_filepath = r''
# filename for XLSX file containing species information
info_filename = ''
# name of sheet in file containing species information
info_sheet = ''
# name of column containing species names
species_col = ''
# name of column containing species colouration
colour_col = ''
# name of column containing information on species groups (e.g. species families, orders)
phylogeny_col = ''

# list of values in colour_col that would count as a 'positive' colour score
correct_colour = ['', '']
# list of groups (i.e. values in phylogeny_col) to include
filter_phylogeny = [''] # put 'ignore' (NOT in list) to ignore and include all sequences

# filepath (without filename) for CSV or XLSX file containing sequences expected to show homology (optional)
homology_folder = r''
# filename for CSV or XLSX file containing sequences expected to show homology (optional)
homology_file = '' # put 'ignore' to ignore and include all sequences
# if an XLSX file with multiple spreadsheets, name of sheet in file containing sequences expected to show homology (optional)
homology_sheet = ''

# include graph(s) of motif counts in red vs non-red species? True/False
include_graphs = False
# list of motifs to produce graphs for
tfbs_list = ['', ''] # put 'all' (NOT in list) to provide graphs for all motifs in the list

# merge insertions from the same species together? True/False
merge_insertions = False

# provide updated database, filtered for phylogeny and with information on colouration added? True/False
# (primarily for diagnostic purposes)
print_tfbsdf = False

# filepath of folder to put output file(s)
output_folder = r''
# filename of output file(s); date will be added to end
# ' - TFBS Dataframe' will be added to the updated database (if requested)
output_basename = ''

#==============================================================================
# READ IN FILES

tfbs_df = pd.read_csv(os.path.join(tfbs_filepath,tfbs_filename))
tfbs_df.reset_index(inplace=True)
info_df = pd.read_excel(os.path.join(info_filepath, info_filename), info_sheet, usecols=[species_col, colour_col, 
                                                                                         phylogeny_col])

if homology_file != 'ignore':
    homology_df = readCsvOrExcel(homology_folder, homology_file, homology_sheet)

if tfbs_list == 'all':
    tfbs_list = tfbs_df[tfbs_col].unique()

#==============================================================================
# FILTER OUT HOMOLOGOUS SEQUENCES

h_sequences = []

if homology_file != 'ignore':
    # go through each group of homologous sequences
    for h in range(0, len(homology_df.columns)):
        
        # get the column of homologous species
        homo_column = list(homology_df.iloc[:, h].dropna())
        h_sequences.append(homo_column)
        
    # flatten homologous list
    if len(h_sequences) > 0:
        h_sequences = np.concatenate(h_sequences).tolist()
        
    # and then filter sequences out of TFBS list
    for i in h_sequences:
        
        tfbs_df = tfbs_df[tfbs_df['sequence_name']!=i]
        
#==============================================================================
# ADD COLORATION INFORMATION and phylogeny if requested

tfbs_df['Colouration'] = ''
if filter_phylogeny != 'ignore': tfbs_df['Group'] = ''

for a in tfbs_df.index:
    
    # get current sequence and convert to species
    # assuming start of sequence name is genus_species
    current_sequence = tfbs_df.loc[a, seq_col]
    current_species = ' '.join(current_sequence.strip().split('_')[0:2])
    
    # if merging insertions is requested, change the sequence name to this
    if merge_insertions: tfbs_df.loc[a, seq_col] = current_species
    
    for b in info_df.index:
        
        # find the species matching the coloration and add to TFBS database
        if current_species == info_df.loc[b, species_col]:
            
            # determine if colouration score is positive or not & add 'yes' or 'no' to colouration
            if info_df.loc[b, colour_col] in correct_colour:
                tfbs_df.loc[a, 'Colouration'] = 'yes'
            else: tfbs_df.loc[a, 'Colouration'] = 'no'
            
            if filter_phylogeny != 'ignore': tfbs_df.loc[a, 'Group'] = info_df.loc[b, phylogeny_col]
            break
            
#==============================================================================
# FILTER FOR PHYLOGENY if requested

if filter_phylogeny != 'ignore':
    
    tfbs_df = tfbs_df[tfbs_df['Group'].isin(filter_phylogeny)]
    
#==============================================================================
# DO TESTS AND CREATE GRAPHS
# for each motif

red_list = []
nored_list = []
totals_list = []
contingency_list = []
percent_list = []

species_list = []

# get the total numbers of red and non-red insertions in the dataset
red_num = len(tfbs_df[tfbs_df['Colouration']=='yes']['sequence_name'].unique())
nored_num = len(tfbs_df[tfbs_df['Colouration']=='no']['sequence_name'].unique())

for t in tfbs_list:
    
    motif_df = tfbs_df[tfbs_df[tfbs_col]==t]

    # print graphs if requested
    if include_graphs:
        plt.figure()
        sns.stripplot(x=motif_df['Colouration'], y=motif_df[count_col], 
        hue=motif_df['Colouration'], hue_order=['yes', 'no'], palette=['crimson', 'steelblue']).set(title=t)
             
    # if merging insertions is requested, drop all duplicates and add the counts together
    # and add the counts for the motif together
    if merge_insertions:
        newmotif_df = motif_df.groupby(['sequence_name'], group_keys=False).first()
        new_counts = motif_df.groupby(['sequence_name'], group_keys=False).sum()
        newmotif_df[count_col] = new_counts[count_col]
        motif_df = newmotif_df
    
    # get the number of red and non-red insertions with this motif
    # and tables with their counts
    red_df = motif_df[motif_df['Colouration']=='yes']
    num_red = len(red_df)
    red_list.append(num_red)
    
    nored_df = motif_df[motif_df['Colouration']=='no']
    num_nored = len(nored_df)
    nored_list.append(num_nored)
    
    totals_list.append(len(motif_df))
    
    # calculate percentage of red species
    if num_red > 0 or num_nored > 0:
        percent_red = num_red / (num_red + num_nored) * 100
        percent_list.append(percent_red)
    else: percent_list.append('')
        
    # create a table with the counts of red and non-red 
    remain_red = red_num - num_red # number of red species without the TFBS
    remain_nored = nored_num - num_nored # number of red species without TFBS
    sum_table = [[num_red, num_nored], [remain_red, remain_nored]]
    contingency_list.append(sum_table)
        
#==============================================================================
# CREATE SUMMARY DATABASE

# create summary dataframe
summary_dict = {'TFBS':tfbs_list, 'Total Sequences':totals_list, 'Red Sequences':red_list, 'Non-Red Sequences':nored_list, 
                    '% Red':percent_list, 'Contingency Table':contingency_list}
    
summary_df = pd.DataFrame.from_dict(summary_dict)

output_name = output_basename + ' ' + datetime.now().strftime('%y%m%d') + '.xlsx'

summary_df.to_excel(os.path.join(output_name), index=False)

if print_tfbsdf:
    df_output = output_basename + ' ' + datetime.now().strftime('%y%m%d') + ' - TFBS Dataframe.xlsx'
    tfbs_df.drop(columns=['index', 'Unnamed: 0'], inplace=True)    
    tfbs_df.to_excel(os.path.join(df_output), index=False)