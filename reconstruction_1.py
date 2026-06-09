# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a dataframe of species information with columns including:
        - a full list of all species names to be included in the final file
        - whether the species shows ketocarotenoid-based red colouration
            NOTE: species colouration should be designated as 'no' or 'yes'; any other values will be classed as missing data
        - the orders of all species
        - the families of all species
            NOTE: order and family columns can be left blank (but must be given!) if not excluding particular phylogenetic groups
        - the tissue type (e.g. bare body part)
    - CSV file containing a list of names, e.g. species names, to change or remove
    - an option to determine which, if any, groups (e.g. orders) to exclude or include
        This allows only certain groups to be included or particular groups to be excluded.
        NOTE: These determines whether groups are completely excluded from the file.
    - an option to determine which, if any, tissue types to exclude and the value to give those excluded tissues
        This allows particular tissue types to be excluded. Including only certain groups has been added but is NOT WORKING
            PROPERLY AND SHOULD NOT BE USED.
        NOTE: to produce a file suitable for BayesTraits, the only suitable values for excluded tissues are '-' (missing), 0 (absence),
            or 1 (presence)
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - removes any tissue types to be excluded
    - excludes or includes only species of particular groups
    - determines the colouration score for each species
    - changes any species names as requested by the user
    - converts names from the form 'genus species' to 'genus_species'

Outputs:
    - file suitable for the Multistate model of BayesTraits with information on colouration:
        - tab-separated table with TXT format
        - columns are, in order, species name / presence of colouration
        - species names are of the form 'genus_species'
        - for coloration, presence is given as 1, absence as 0, and missing data as -

"""

# IMPORTS
import pandas as pd
import os

#==============================================================================
# USER INPUTS
# filepath (without filename) for XLSX file containing species information, including full list of species names and colouration
coloration_filepath = r''
# filename of XLSX file containing species information
coloration_filename = r''
# name of column containing species names
spnames_col = ''
# name of column containing species colouration - colouration should be designated 'no' or 'yes'
# any other values will be classed as missing data
colour_col = ''
# name of column containing species orders
order_col = ''
# name of column containing species families
family_col = ''
# name of column containing tissue types
tissue_col = ''

# filepath (without filename) of CSV file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the species information file, and a new name column
changes_filepath = r''
# filename of CSV file containing species names to change
changes_filename = '' # put 'n/a' to ignore
# name of column containing old names to change/exclude
origname_col = ''
# name of column containing new names - will exclude species if left blank
newname_col = ''

# exclusion criteria for groups (i.e. values in order_col or family_col)
# 'include' = will include groups in list; 'exclude' = will exclude groups in list; 'ignore' = ignore setting and use full list
setting_group = '' 
# list of groups to include/exclude (optional)
groups_list = ['', '']

# exclusion criteria for tissue types (i.e. values in tissue_col)
# 'exclude' = will exclude groups in list; 'ignore' = ignore setting and consider all tissue types
setting_tissue = '' 
# list of tissues to exclude (optional)
tissues_list = ['', '']
# value to give species with excluded tissues
# the appropriate values for a file suitable for BayesTraits are '-' (missing), 0 (absence) or 1 (presence)
excltissue_score = 0
#### NOTE: 'include' has been added but is NOT WORKING PROPERLY AND SHOULD NOT BE USED

# filepath of folder to put output file
save_folder = r''

#==============================================================================
# MAKE INITIAL DATA FRAME
# make data frame containing species names & red coloration from the file containing red coloration
# then match up the names to get a full dataset

coloration_file = os.path.join(coloration_filepath, coloration_filename)

    # create data frames
precoloration_df = pd.read_excel(coloration_file, usecols=[spnames_col, colour_col, order_col, family_col, tissue_col])

if changes_filename != 'n/a': 
    changes_file = os.path.join(changes_filepath, changes_filename)
    changes_df = pd.read_csv(changes_file)
else: changes_file = 'n/a'
bad_list = []
other_badlist = []

    # create list of tissue types to be *included*
all_tissues = list(set(precoloration_df['Tissue Type']))

if setting_tissue == 'ignore':
    included_tissues = all_tissues
elif setting_tissue == 'include':
    included_tissues = tissues_list
elif setting_tissue == 'exclude':
    included_tissues = all_tissues
    for l in tissues_list:
        included_tissues.remove(l)
else: 
    print('Error! Unsure which tissues to exclude, so have included all.')
    included_tissues = all_tissues        

    # remove/include species according to criteria
binomialname_list = []
coloration_list = []
tissuetype_list = []

if setting_group != 'ignore':
    for p in range(0, len(precoloration_df)):
        order = precoloration_df.loc[p, 'Order']
        family = precoloration_df.loc[p, 'Family']
        
        not_found = True
        for g in groups_list:
            if setting_group == 'include' and (order == g or family == g):
                binomialname_list.append(precoloration_df.loc[p, spnames_col])
                coloration_list.append(precoloration_df.loc[p, colour_col])
                tissuetype_list.append(precoloration_df.loc[p, tissue_col])
                break
            elif setting_group == 'exclude' and (order == g or family == g):
                not_found = False
        
        if setting_group == 'exclude' and not_found == True:
            binomialname_list.append(precoloration_df.loc[p, spnames_col])
            coloration_list.append(precoloration_df.loc[p, colour_col])
            tissuetype_list.append(precoloration_df.loc[p, tissue_col])
            
    coloration_dict = {spnames_col:binomialname_list, colour_col:coloration_list, tissue_col:tissuetype_list}
    coloration_df = pd.DataFrame(coloration_dict)

else: 
    coloration_df = precoloration_df.drop([order_col, family_col], axis=1)
    

for c in range(0, len(coloration_df)):
    species_name = coloration_df.loc[c, spnames_col]

# CHANGE SPECIES NAMES
# and note which species to exclude later, based on changes file

    if changes_file != 'n/a':
        for ch in range(0, len(changes_df)):
            original_name = changes_df.loc[ch, origname_col]
            if original_name == species_name:
                new_name = changes_df.loc[ch, newname_col]
                if pd.isnull(new_name):
                    bad_list.append(original_name.replace(' ', '_'))
                else:
                    coloration_df.loc[c, spnames_col] = new_name
                    species_name = new_name
                break
    
# CONVERT VALUES
# all species names to remove hyphens
# all coloration values to be either 0 (no coloration) or 1 (coloration) - taking inclusion/exclusion criteria into account
# and all length values to be either:
        # 1 -> contains insertion above cutoff length
        # 0 -> valid region length but does not contain insertion above cutoff length
        # - -> did not produce valid region length
        
    species_underscore = species_name.replace(' ', '_')
    coloration_df.loc[c, spnames_col] = species_underscore
    
    coloration = coloration_df.loc[c, colour_col]
    tissue_type = coloration_df.loc[c, tissue_col]

    if tissue_type in included_tissues:
        if coloration == 'no': colour_score = 0
        elif coloration == 'yes': colour_score = 1
        else: colour_score = '-'
        
    else: colour_score = excltissue_score
    
    coloration_df.loc[c, colour_col] = colour_score

coloration_df = coloration_df.drop([tissue_col], axis = 1)

# CHANGE NAMES OF COLUMNS
# as they should not contain spaces    
binary_df = coloration_df.rename(columns = {spnames_col:'species_name', colour_col:'coloration'})

# and also exclude values from earlier (nb: have to re-look-up rows because at some point they get mixed up)
for b in bad_list:
    for df in range(0, len(binary_df)):
        if binary_df.loc[df, 'species_name'] == b:
            bad_row = df
            other_badlist.append(bad_row)
binary_df.drop(binary_df.index[other_badlist], inplace = True)
        
# EXPORT DATA FRAME

#sort data frame alphabetically
binary_df.sort_values('species_name', inplace = True)

#ask for input for name of output file
df_name = ''
while df_name.strip().split('.')[-1] != 'txt':
    print('What would you like to call your output (must be a TXT file)?')
    df_name = input()
df_filepath = os.path.join(save_folder, df_name)

# create TXT file containing final dataframe
binary_df.to_csv(df_filepath, sep='\t', index=False, header=False)

