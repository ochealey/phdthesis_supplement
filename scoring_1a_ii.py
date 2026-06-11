# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a dataframe of species information with columns including:
        - a full list of all species names to be included in the final file
        - whether the species shows ketocarotenoid-based red colouration
        NOTE: species should be designated as 'no' or 'yes'; any other values will be classed as missing data
        - the orders of all species
        - the families of all species
        NOTE: order and family columns can be left blank (but must be given!) if not excluding particular groups
        - the tissue type (e.g. bare body part)
    - CSV file containing a list of all region lengths
        NOTE: if the region length is not given, it is classed as missing (-)
    - CSV file containing a list of names, e.g. species names, to change or remove
    - an option to determine which, if any, groups (e.g. orders) to exclude or include
        This allows only certain groups to be included or particular groups to be excluded.
        NOTE: These determines whether groups are completely excluded from the file.
        NOTE: set as 'ignore' to ignore
    - an option to determine which, if any, tissue types to exclude
        This allows particular tissue types to be excluded. Including only certain groups has been added but is NOT WORKING
            PROPERLY AND SHOULD NOT BE USED.
        NOTE: Excluding a tissue type will set its colouration type to missing (-), NOT completely remove the species from the file.
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - removes any tissue types to be excluded
    - excludes or includes only species of particular groups
    - checks the region length against the threshold value and gives as equal or longer (1), shorter (0), or unknown (-)
    - determines the colouration score for each species
    - changes any species names as requested by the user
    - converts names from the form 'genus species' to 'genus_species'

Outputs:
    - file suitable for the Discrete model of BayesTraits with information on long region length presence and colouration:
        - tab-separated table with TXT format
        - columns are, in order, species name / presence of colouration / presence of long region length or insertion
        - species names are of the form 'genus_species'
        - for both coloration and long region length presence, presence is given as 1, absence as 0, and missing data as -

"""

# IMPORTS
import pandas as pd
import os

#==============================================================================
# USER INPUTS
# filepath for XLSX containing species information, including full list of species and colouration
coloration_file = r''
# name of sheet in file containing species information
colour_sheet = ''
# name of column containing species names
colour_names = ''
# name of column containing species colouration - colouration should be designated 'no' or 'yes'
# any other values will be classed as missing data
colour_column = ''
# name of column containing orders
order_column = ''
# name of column containing families
family_column = ''
# name of column containing tissue types
tissue_column = ''

# filepath for CSV file containing region lengths
length_file = r''
# name of column containing species names
length_names = ''
# name of column containing region lengths
lengths_column = ''

# region length cutoff - lengths at or above this length only will be counted
cutoff_length = 0 #bp

# filepath of CSV file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
changes_file = r''
old_column = '' # name of column containing old names to change/exclude
new_column = '' # name of column containing new names - will exclude species if left blank

# exclusion criteria for groups (i.e. values in order_column or family_column)
# 'include' = will include groups in list; 'exclude' = will exclude groups in list; 'ignore' = ignore setting and use full dataframe
setting_group = ''
# list of groups to include/exclude (optional)
groups_list = ['']

# exclusion criteria for tissue types (i.e. values in tissue_column)
# 'exclude' = will exclude groups in list; 'ignore' = ignore setting and consider all tissue types
setting_tissue = '' 
# note that excluded tissues will be automatically set to 'n/a' in the traits file
# list of tissues to exclude (optional)
tissues_list = ['']
#### NOTE: include has been added but is NOT WORKING PROPERLY AND SHOULD NOT BE USED

# filepath of folder to put output file
output_folder = r''

#==============================================================================
# MAKE INITIAL DATA FRAME
# make data frame containing species names & red coloration from the file containing red coloration
# and separate data frame containing species names & lengths from the file containing lengths
# then match up the names to get a full dataset
# nb: only birds are being imported

    # create data frames
precoloration_df = pd.read_excel(coloration_file, colour_sheet, usecols=[colour_names, colour_column, order_column, family_column, tissue_column])
length_df = pd.read_csv(length_file)
changes_df = pd.read_csv(changes_file)
bad_list = []
other_badlist = []

    # create list of tissue types to be *included*
all_tissues = list(set(precoloration_df[tissue_column]))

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

    # remove/include species according to phylogeny inclusion/exclusion criteria
binomialname_list = []
coloration_list = []
tissuetype_list = []

if setting_group != 'ignore':
    for p in range(0, len(precoloration_df)):
        order = precoloration_df.loc[p, order_column]
        family = precoloration_df.loc[p, family_column]
        
        not_found = True
        for g in groups_list:
            if setting_group == 'include' and (order == g or family == g):
                binomialname_list.append(precoloration_df.loc[p, colour_names])
                coloration_list.append(precoloration_df.loc[p, colour_column])
                tissuetype_list.append(precoloration_df.loc[p, tissue_column])
                break
            elif setting_group == 'exclude' and (order == g or family == g):
                not_found = False
        
        if setting_group == 'exclude' and not_found == True:
            binomialname_list.append(precoloration_df.loc[p, colour_names])
            coloration_list.append(precoloration_df.loc[p, colour_column])
            tissuetype_list.append(precoloration_df.loc[p, tissue_column])
            
    coloration_dict = {colour_names:binomialname_list, colour_column:coloration_list, tissue_column:tissuetype_list}
    coloration_df = pd.DataFrame(coloration_dict)

else: 
    coloration_df = precoloration_df.drop([order_column, family_column], axis = 1)

    # then add an empty column to the coloration dataframe
coloration_df['length'] = ''

    # and fill it with the appropriate lengths
for c in range(0, len(coloration_df)):
    species_name = coloration_df.loc[c, colour_names]
    for l in range(0, len(length_df)):
        possible_name = length_df.loc[l, length_names]
        if possible_name == species_name:
            coloration_df.loc[c, 'length'] = length_df.loc[l, lengths_column]
            break
 
#==============================================================================
# CHANGE SPECIES NAMES
# and note which species to exclude later, based on changes file
    for ch in range(0, len(changes_df)):
        original_name = changes_df.loc[ch, old_column]
        if original_name == species_name:
            new_name = changes_df.loc[ch, new_column]
            if pd.isnull(new_name):
                bad_list.append(original_name.replace(' ', '_'))
            else:
                coloration_df.loc[c, colour_names] = new_name
                species_name = new_name
            break
        
#==============================================================================
# CONVERT VALUES
# all species names to remove hyphens
# all coloration values to be either 0 (no coloration) or 1 (coloration)
# and all length values to be either 0 (below cutoff) or 1 (above cutoff) - taking inclusion/exclusion criteria into account
    species_underscore = species_name.replace(' ', '_')
    coloration_df.loc[c, colour_names] = species_underscore
    
    coloration = coloration_df.loc[c, colour_column]
    tissue_type = coloration_df.loc[c, tissue_column]
    
    if tissue_type in included_tissues:
        if coloration == 'no': colour_score = 0
        elif coloration == 'yes': colour_score = 1
        else: colour_score = '-'
        
    else: colour_score = '-'
    
    coloration_df.loc[c, colour_column] = colour_score
    
    length = coloration_df.loc[c, 'length']
    try: 
        length = int(length) # as the lengths seem not to be recognised as ints although they are whole numbers
    except: pass

    if type(length) == int:
        if length < cutoff_length: length_score = 0
        elif length >= cutoff_length: length_score = 1
    else: length_score = '-'
    coloration_df.loc[c, 'length'] = length_score

# drop tissue_column column
coloration_df = coloration_df.drop([tissue_column], axis = 1)

# CHANGE NAMES OF COLUMNS
# as they should not contain spaces    
binary_df = coloration_df.rename(columns = {colour_names:'species_name', colour_column:'coloration'})

# and also exclude values from earlier (nb: have to re-look-up rows because at some point they get mixed up)
for b in bad_list:
    for df in range(0, len(binary_df)):
        if binary_df.loc[df, 'species_name'] == b:
            bad_row = df
            other_badlist.append(bad_row)
binary_df.drop(binary_df.index[other_badlist], inplace = True)
        
#==============================================================================
# EXPORT DATA FRAME

#sort data frame alphabetically
binary_df.sort_values('species_name', inplace = True)

#ask for input for name of output file
df_name = ''
while df_name.strip().split('.')[-1] != 'txt':
    print('What would you like to call your output (must be a TXT file)?')
    df_name = input()
df_filepath = os.path.join(output_folder, df_name)

# create TXT file containing final dataframe
binary_df.to_csv(df_filepath, sep='\t', index=False, header=False)

