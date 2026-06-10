# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing the following summary statistics for a set of sequences:
        - the lengths of the sequences, including Ns
        - the N-adjusted lengths of the sequences
        - the coverage of the sequences by repetitive elements
        - the % coverage of the sequences by repetitive elements, using length including Ns
        - the % coverage of the sequences by repetitive elements, using N-adjusted length
        - the number of hits by repetitive elements
        - the number of unique hits by repetitive elements (i.e. where each repetitive element is only counted once)
        NOTE: the 'repeat_1a' program produces these summary statistics from (XLSX-converted) RepeatMasker output - see that file for more 
            information. The column names used in files produced using 'repeat_1a' are given in the USER INPUTS section below next to the 
            relevant variables. As this program just averages values for homologous sequences, any numerical statistics could theoretically 
            be included.
    - CSV or XLSX file containing sequences that are expected to be homologous with the following structure:
        - each column is a list of sequences that are expected to be homologous. Every sequence in a given column is homologous with 
            every other sequence in the column.
        - no columns should have headers
        - the columns do not have to be the same length
    - location and name of the output file    
To change inputs, see USER INPUTS section.

Then:
    - identifies all homologous sequences 
    - for each set of homologous sequences, collates their summary statistics by averaging the values for each statistic across the set of
        species and calculating the standard deviation (STD)
        NOTE: species not found in the summary statistic file will be given a value of '0' for all statistics
        NOTE: sequence length will be be left blank
    - does not change the entries for unique sequences (i.e. those not mentioned in the file of homologous sequences)
    
Outputs:
    - an XLSX file with a table containing the following information, for each sequence or set of homologous sequences:
        - length of the sequence, including Ns ('Query Length')
            NOTE: this is blank for sets of homologous sequences
        - N-adjusted length of the sequence ('N-Adjusted Length')
            NOTE: this is blank for sets of homologous sequences
        - average and STD of coverage of the sequence by repetitive elements, ('Query Coverage' and 'Coverage STD')
        - average and STD of percentage coverage of the sequence, using length including Ns ('% Coverage' and '% Coverage STD')
        - average and STD of percentage coverage of the sequence, using N-adjusted length ('N-Adjusted % Coverage' and 'N-Adjusted 
            % Coverage STD')
        - average and STD of number of hits by repetitive elements ('Hit #' and 'Hit # STD')
        - average and STD of number of unique hits by repetitive elements (i.e. where each repetitive element is only counted once per 
            sequence; 'Unique Hit #' and 'Unique Hit # STD')

"""
#------------------------------------------------------------------------------
# IMPORTS

from datetime import datetime
import numpy as np
import os
import pandas as pd
import re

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
        
        opened_df.set_index('Query', inplace=True)

    return(opened_df)

#------------------------------------------------------------------------------
# USER INPUTS

# filepath (without filename) for XLSX file containing summary of repetitive element content in a set of sequences
te_folder = r''
# filename of XLSX file containing summary of repetitive element content in a set of sequences
te_file = ''
# name of column containing the sequence names
query_col = ''
# name of column containing the sequence lengths, including Ns
length_col = '' # 'Query Length' in output from the 'repeat_1a' program
# name of column containing the N-adjusted sequence lengths
adjlength_col = '' # 'N-Adjusted Length' in output from the 'repeat_1a' program
# name of column containing the length (in bp) of the sequence covered by repetitive elements
coverage_col = '' # 'Query Coverage' in output from  the 'repeat_1a' program
# name of column containing the % coverage of the sequence by repetitive elements, using length including Ns
percent_col = '' # '% Coverage' in output from  the 'repeat_1a' program
# name of column containing the % coverage of the sequence by repetitive elements, using N-adjusted length
adjpercent_col = '' # 'N-Adjusted % Coverage' in output from  the 'repeat_1a' program
# name of column containing the number of hits by repetitive elements
hit_col = '' # 'Hit #' in output from  the 'repeat_1a' program
# name of column containing the number of unique hits by repetitive elements (i.e. where each repetitive element is only counted once)
unique_hitcol = '' # 'Unique Hit #' in output from  the 'repeat_1a' program

# filepath (without filename) for CSV or XLSX file containing sequences expected to show homology
homology_folder = ''
# filename for CSV or XLSX file containing sequences expected to show homology
homology_file = ''
# if an XLSX file, name of sheet in file containing sequences expected to show homology
homology_sheet = ''

# filepath of folder to put output file
output_folder = r''
# filename of output file; date will also be added to end
output_basename = ''

#------------------------------------------------------------------------------
# READ IN FILES

te_df = pd.read_excel(os.path.join(te_folder, te_file), usecols=[query_col, 
                            length_col, adjlength_col, coverage_col, percent_col, 
                            adjpercent_col, hit_col, unique_hitcol])
homology_df = readCsvOrExcel(homology_folder, homology_file)

#------------------------------------------------------------------------------
# CREATE LISTS FOR SUMMARY DATAFRAME
sequence_list = []
length_list = []
adjlength_list = []
coverage_list = []
coveragestd_list = []
percent_list = []
percentstd_list = []
adjpercent_list = []
adjpercentstd_list = []
hit_list = []
hitstd_list = []
uniquehit_list = []
unihitstd_list = []

#------------------------------------------------------------------------------
# CALCULATE AVERAGES FOR HOMOLOGOUS SEQUENCES

# create list of names for homologous sequences (just query / query / query etc)
# and works out means and standard deviations for each value
hqueries_list = []

for h in homology_df.columns:
    
    current_name = ''
    hlengths = []
    hadjlengths = []
    hcoverage = []
    hpercent = []
    hadjpercent = []
    hhits = []
    hunique = []
    counter = 0

    # add name to list of names
    for i in homology_df.index:
        
        current_query = homology_df.loc[i, h]
        if pd.isnull(current_query): continue
        if i != 0: current_name = current_name + ' / '
        
        current_name = current_name + current_query
        hqueries_list.append(current_query)
        counter = counter + 1 #count the number of queries in this column
        
        found_query = False
        # then find the correct query and add in the values to the list for the current colum
        for t in te_df.index:
            if te_df.loc[t, query_col] == current_query:
                hlengths.append(te_df.loc[t, length_col])
                hadjlengths.append(te_df.loc[t, adjlength_col])
                hcoverage.append(te_df.loc[t, coverage_col])
                hpercent.append(te_df.loc[t, percent_col])
                hadjpercent.append(te_df.loc[t, adjpercent_col])
                hhits.append(te_df.loc[t, hit_col])
                hunique.append(te_df.loc[t, unique_hitcol])
                
                found_query = True
                
        # if the query cannot be found, assume it is not there 
        # (add 0 across the board so averages & stds are accurate)
        if found_query == False:   
            hlengths.append(0)
            hcoverage.append(0)
            hpercent.append(0)
            hadjpercent.append(0)
            hhits.append(0)
            hunique.append(0)

    # for each column, calculate the summary statistics (mean & std) for each
    # category and then add to dataframe
    # except lengths, which should be left blank as this cannot be determined accurately
    sequence_list.append(current_name)
    length_list.append('')
    adjlength_list.append('')
    coverage_list.append(np.average(hcoverage))
    coveragestd_list.append(np.std(hcoverage))
    percent_list.append(np.average(hpercent))
    percentstd_list.append(np.std(hpercent))
    adjpercent_list.append(np.average(hadjpercent))
    adjpercentstd_list.append(np.std(hadjpercent))
    hit_list.append(np.average(hhits))
    hitstd_list.append(np.std(hhits))
    uniquehit_list.append(np.average(hunique))
    unihitstd_list.append(np.std(hunique))

#------------------------------------------------------------------------------
# GO THROUGH TE SUMMARY AND ADD IN SPECIES WITH UNIQUE INSERTIONS

for t in te_df.index:

    # check if sequence belongs to a homologous sequence
    current_query = te_df.loc[t, query_col]
    
    # if it does not, then add to the summary dataframe
    if current_query not in hqueries_list:
        sequence_list.append(te_df.loc[t, query_col])
        length_list.append(te_df.loc[t, length_col])
        adjlength_list.append(te_df.loc[t, adjlength_col])
        coverage_list.append(te_df.loc[t, coverage_col])
        coveragestd_list.append('')
        percent_list.append(te_df.loc[t, percent_col])
        percentstd_list.append('')
        adjpercent_list.append(te_df.loc[t, adjpercent_col])
        adjpercentstd_list.append('')
        hit_list.append(te_df.loc[t, hit_col])
        hitstd_list.append('')
        uniquehit_list.append(te_df.loc[t, unique_hitcol])
        unihitstd_list.append('')

#------------------------------------------------------------------------------
# CREATE SUMMARY DATA FRAME

summary_dict = {'Query Sequence':sequence_list, 'Query Length':length_list, 
                'N-Adjusted Length':adjlength_list, 'Query Coverage':coverage_list, 
                'Coverage STD':coveragestd_list, '% Coverage':percent_list, 
                '% Coverage STD':percentstd_list, 'N-Adjusted % Coverage':adjpercent_list,  
                'N-Adjusted % Coverage STD':adjpercentstd_list, 'Hit #':hit_list, 
                'Hit # STD':hitstd_list, 'Unique Hit #':uniquehit_list, 
                'Unique Hit # STD':unihitstd_list}
summary_df = pd.DataFrame.from_dict(summary_dict)

#==============================================================================
# OUTPUT DATAFRAME

output_name = output_basename + ' ' + datetime.now().strftime('%y%m%d') + '.xlsx'

summary_df.to_excel(os.path.join(output_name), index=False)