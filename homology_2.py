# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV or XLSX file containing a table of BLAST hits with the following structure:
        - each column is a query sequence, i.e. each column is a single query search
        - each row is a database sequence
        NOTE: this is the format produced by the 'homology_1' program
    - the value to treat as negative (i.e. no hit was found) in the table of BLAST hits
        NOTE: use 'n/a' if empty cells should be considered negative values
    - CSV or XLSX file containing sequences that are expected to be homologous with the following structure:
        - each column is a list of sequences that are expected to be homologous. Every sequence in a given column is homologous with 
            every other sequence in the column. In other words, if two sequences show a BLAST hit and are in the same column in
            this file, then their hit will be considered expected.
        - no columns should have headers
        - the columns do not have to be the same length
        NOTE: set as 'ignore' to ignore - in this case, all hits except between a query and itself will be treated as unexpected
    - HEX codes of colours (e.g. '#FFFFFF') to colour the following types of BLAST hit:
        - hits between a query and itself (i.e. if the query sequence was also in the database, and matched to itself)
        - hits that were expected and found
        - hits that were expected and NOT found
        - hits that were unexpected
        NOTE: the background is white, so setting a colour to white will effectively remove it
        NOTE: other types of colour code may work, but have not been tested
    - location and name of the output file
To change inputs, see USER INPUTS section.

Then:
    - checks every hit in the table of BLAST hits and determines whether it is:
        - a hit between a query and itself
        - an expected hit
        - an unexpected hit
    - finds all query-database combinations where a hit was expected but is not actually found
    - assigns the appropriate colours to each hit type
    - filters the table of BLAST hits by the different hit types

Output:
    - an XLSX file containing the following information:
        - the original BLAST table provided, coloured by type of hit ('Full Table')
        - a table containing only hits that were both expected and found ('Exp Homologous Sequences Only')
        - a table containing only unexpected hits ('Unexpected Sequences Only')
        - a table containing only expected hits, regardless of whether a hit was actually found ('All Expected Sequences Only')
        - a list of the sequences that showed unexpected hits ('Unexpected Sequences (List)')
            NOTE: this list has two columns, one for the query and one for the database sequence
            This is essentially the 'Unexpected Sequences Only' table in list form.

"""
# IMPORTS

import os
import pandas as pd
import numpy as np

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
        
        opened_df.set_index(index_col, inplace=True)

    return(opened_df)

#==============================================================================
# applies created colour map to main dataframe

def applyColour(colour_cell, colour):
    
    highlight = 'background-color: ' + colour
    
    return(highlight)    
    
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath (without filename) for CSV or XLSX file containing table of BLAST hits
matrix_folder = r''
# filename for CSV or XLSX file containing table of BLAST hits
matrix_file = ''
# if an XLSX file with multiple spreadsheets, name of sheet in file containing table of BLAST hits (optional)
matrix_sheet = ''
# value which indicates a negative result, e.g. 'none', 0; put 'n/a' if negative results are indicated by an empty cell
none_value = ''
# name of column containing the index, i.e. the column of database sequences
# this should usually be the first column
index_col = ''

# filepath (without filename) for CSV or XLSX file containing sequences expected to show homology
homology_folder = r''
# filename for CSV or XLSX file containing sequences expected to show homology
homology_file = '' # put 'ignore' to ignore
# if an XLSX file with multiple spreadsheets, name of sheet in file containing sequences expected to show homology
homology_sheet = ''

# HEX codes of colours to use to mark different types of BLAST hit
self_colour = '' # colour to mark hits against the same sequence (autologous hits)
homo_colour= '' # colour to mark hits that were expected and found
nohomo_colour = '' # colour to mark hits that were expected, but not found
hetero_colour = '' # colour to mark unexpected hits

# filepath of folder to put output file
save_folder = r''
# filename of output file; must be an XLSX file
save_basename = ''

#==============================================================================
# READ IN DATA FRAMES FROM FILES

matrix_df = readCsvOrExcel(matrix_folder, matrix_file, matrix_sheet)
if homology_file != 'ignore':
    homology_df = readCsvOrExcel(homology_folder, homology_file, homology_sheet)
else: homology_df = pd.DataFrame()

#==============================================================================
# MARK COLOURS BASED ON TABLE

# create blank dataframe to add colours into
shadow_df = pd.DataFrame('white', index=matrix_df.index, columns=matrix_df.columns)

# create lists to make lists of names
heteroq_list = []
heterod_list = []

# go through each query, i.e. each row
# noting that the first one is the row name
for q in range(0, len(matrix_df)):
    
    h_sequences = [] # empty list for homologous sequences
    
    #--------------------------------------------------------------------------
    # go through each group of homologous sequences
    for h in range(0, len(homology_df.columns)):
        
        # get the column of homologous species
        homo_column = list(homology_df.iloc[:, h].dropna())
        
        # look for the current query sequence (given in the first column of the row)
        for i in range(0, len(homo_column)):
                        
            # if found, then add the entire column to h_sequences
            # and move to the next group
            if homo_column[i] == matrix_df.index[q]:
                h_sequences.append(homo_column)
                break
    
    # flatten homologous list
    if len(h_sequences) > 0:
        h_sequences = np.concatenate(h_sequences).tolist()

    #--------------------------------------------------------------------------
    # go through each database sequence for that query, i.e. each column in the row
    # and mark accordingly
    
    for d in range(0, len(matrix_df.columns)):
        
        current_cell = matrix_df.iat[q, d]
        
        # check if it's the same sequence
        if matrix_df.columns[d] == matrix_df.index[q]:
            shadow_df.iat[q, d] = 'self'
            continue
        
        homo_found = False

        # go through homologous sequences
        for s in range(0, len(h_sequences)):

            # if a hit is expected due to homology
            if matrix_df.columns[d] == h_sequences[s]:
                
                # and there is a hit, then colour as homologous
                if (none_value == 'n/a' and not np.isnan(current_cell)) or (none_value != 'n/a' and current_cell != none_value):
                    shadow_df.iat[q, d] = 'homo'
                    homo_found = True
                
                # if there is no hit, then colour as missing expected hit
                elif (none_value == 'n/a' and np.isnan(current_cell)) or (none_value != 'n/a' and current_cell == none_value):
                    shadow_df.iat[q, d] = 'nohomo'

            
        # if no homology but there is a hit found, colour as not homologous
        if ((none_value == 'n/a' and not np.isnan(current_cell)) or (none_value != 'n/a' and current_cell != none_value)) and (homo_found == False):
            shadow_df.iat[q, d] = 'hetero'
            
            # add query & database to lists
            heteroq_list.append(matrix_df.index[q])
            heterod_list.append(matrix_df.columns[d])

#--------------------------------------------------------------------------
# CREATE SMALLER DATAFRAMES

# for homologous hits, non-homologous hits and all expected homologous hits
homo_df = matrix_df[shadow_df=='homo'].dropna(how='all').dropna(how='all', axis=1)
hetero_df = matrix_df[shadow_df=='hetero'].dropna(how='all').dropna(how='all', axis=1)

# have to replace blank non-homologous expected hits temporarily
allhomo_df = matrix_df.copy().astype('object') #astype('object') as 'nohomo' is incompatible with float64 type
for col in range(0, len(allhomo_df.columns)):
    for row in range(0, len(allhomo_df)):
        
        if shadow_df.iat[row, col] == 'nohomo':
            allhomo_df.iat[row, col] = 'nohomo'

allhomo_df = allhomo_df[(shadow_df=='nohomo') | (shadow_df=='homo')].dropna(how='all').dropna(how='all', axis=1)

# and lists of hits
heterolist_dict = {'Query':heteroq_list, 'Database':heterod_list}
heterolist_df = pd.DataFrame(heterolist_dict)

#--------------------------------------------------------------------------
# ADD STYLE TO MAIN DATAFRAME

# add in colours instead of types
colour_df = shadow_df.replace('homo', homo_colour).replace('hetero', 
                              hetero_colour).replace('self', self_colour).replace('nohomo', nohomo_colour)

matrix_styler = matrix_df.style.apply(lambda col:
                      'background-color: ' + colour_df[col.name])

#--------------------------------------------------------------------------
# ADD STYLE TO AUXILIARY DATAFRAMES

homocolour_df= colour_df[shadow_df=='homo'].dropna(how='all').dropna(how='all', axis=1)
homo_styler = homo_df.style.apply(lambda col: 'background-color: ' + homocolour_df[col.name])

hetcolour_df= colour_df[shadow_df=='hetero'].dropna(how='all').dropna(how='all', axis=1)
hetero_styler = hetero_df.style.apply(lambda col: 'background-color: ' + hetcolour_df[col.name])

ahcolour_df= colour_df[(shadow_df=='nohomo') | (shadow_df=='homo')].dropna(how='all').dropna(how='all', axis=1)
allhomo_df.replace('nohomo', np.nan, inplace=True) # remove nohomo labels
allhomo_styler = allhomo_df.style.apply(lambda col: 'background-color: ' + ahcolour_df[col.name])


#--------------------------------------------------------------------------
# SAVE FILE
with pd.ExcelWriter(os.path.join(save_folder, save_basename)) as writer:
    matrix_styler.to_excel(writer, sheet_name="Full Table")
    homo_styler.to_excel(writer, sheet_name='Exp Homologous Sequences Only')
    hetero_styler.to_excel(writer, sheet_name='Unexpected Sequences Only')
    allhomo_styler.to_excel(writer, sheet_name='All Expected Sequences Only')
    heterolist_df.to_excel(writer, sheet_name='Unexpected Sequences (List)')











