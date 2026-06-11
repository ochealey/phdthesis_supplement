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
    NOTE: this is so any species without valid region lengths are excluded even if an insertion is known to be present
    - CSV file containing a dataframe with columns including:
        - the length of each insertion
        - the species each insertion was found in.
        NOTE: Each individual insertion should be in a separate row. Not all species have to be included. Shared insertions
            should be given separately.
        - whether the insertion was recent or old (optional, but must be included if recent insertions are filtered for)
    - CSV file containing a list of names, e.g. species names, to change or remove
    - an option to determine which, if any, groups (e.g. orders) to exclude or include
        This allows only certain groups to be included or particular groups to be excluded.
        NOTE: These determines whether groups are completely excluded from the file.
    - an option to determine which, if any, tissue types to exclude
        This allows particular tissue types to be excluded. Including only certain groups has been added but is NOT WORKING
            PROPERLY AND SHOULD NOT BE USED.
        NOTE: Excluding a tissue type will set its colouration type to missing (-), NOT completely remove the species from the file.
    - an option to remove old insertions, i.e. insertions found in multiple families
        NOTE: Excluding any old insertions will mean that species with ONLY old insertions will be classed as not having an
            insertion (0), not as missing data.
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - removes any tissue types to be excluded
    - excludes or includes only species of particular groups
    - checks if each species has a valid region length (ie not missing), and gives the insertion data as missing if not
    - for species with valid insertion length, checks if each species has an insertion of the same or greater length than 
        the cutoff
        NOTE: in the case of multiple insertions, the longest will be used
    - determines the colouration score for each species
    - changes any species names as requested by the user
    - converts names from the form 'genus species' to 'genus_species'

Outputs:
    - file suitable for the Discrete model of BayesTraits with information on insertion presence and colouration:
        - tab-separated table with TXT format
        - columns are, in order, species name / presence of colouration / presence of long region length or insertion
        - species names are of the form 'genus_species'
        - for both coloration and insertion presence, presence is given as 1, absence as 0, and missing data as -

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

# filepath for CSV file containing insertion lengths
insertions_file = r''
# name of column containing species names
insertion_names = ''
# name of column containing insertion lengths
insertion_column = ''
# name of column containing information on recent or old - should be designated as 'recent' or 'old'
# only required if recent_only == True
recent_column = ''

# insertion length cutoff - only insertions at or above this length will be counted
cutoff_length = 0 #bp

# filepath of file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
changes_file = r''
old_column = '' # name of column containing old names to change/exclude
new_column = '' # name of column containing new names - will exclude species if left blank

# exclusion criteria for groups (i.e. values in order_column or family_column)
# 'include' = will include groups in list; 'exclude' = will exclude groups in list; 'ignore' = ignore setting and use full dataframe
setting_group = 'ignore' 
# list of groups to include/exclude (optional)
groups_list = ['']

# exclusion criteria for tissue types (i.e. values in tissue_column)
# 'exclude' = will exclude groups in list; 'ignore' = ignore setting and consider all tissue types
setting_tissue = 'ignore' 
# list of tissues to exclude (optional)
tissues_list = ['']
# note that excluded tissues will be automatically set to 'n/a' in the traits file
#### NOTE: include has been added but is NOT WORKING PROPERLY AND SHOULD NOT BE USED

# include recent insertions (ie within a family) only?; True/False
recent_only = False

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
insertions_df = pd.read_csv(insertions_file)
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

    # remove/include species according to criteria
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
    coloration_df = precoloration_df.drop([order_column, family_column], axis=1)

    # then add two empty columns to the coloration dataframe
coloration_df['length'] = ''
coloration_df['insertion'] = ''

    # and check to see if the species has an insertion
for c in range(0, len(coloration_df)):
    insertion_length = 0
    species_name = coloration_df.loc[c, colour_names]
    for l in range(0, len(insertions_df)):
        possible_name = insertions_df.loc[l, insertion_names]
        if possible_name == species_name:
            
            # if there are multiple entries, then choose the longest one
            new_insertion = int(insertions_df.loc[l, insertion_column])
            if new_insertion > insertion_length:
                
                # if recent_only = True, then include only recent insertions
                if recent_only == False or (recent_only == True and insertions_df.loc[l, recent_column] == 'recent'):
                    insertion_length = new_insertion
            
    coloration_df.loc[c, 'insertion'] = insertion_length
    
    # then fill in with the region lengths
    for m in range(0, len(length_df)):
        possible_name = length_df.loc[m, length_names]
        if possible_name == species_name:
            coloration_df.loc[c, 'length'] = length_df.loc[m, lengths_column]
            break
    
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
# all coloration values to be either 0 (no coloration) or 1 (coloration) - taking inclusion/exclusion criteria into account
# and all length values to be either:
        # 1 -> contains insertion above cutoff length
        # 0 -> valid region length but does not contain insertion above cutoff length
        # - -> did not produce valid region length
        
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
    
    insertion_length = coloration_df.loc[c, 'insertion']
    region_length = coloration_df.loc[c, 'length']
    
    insertion_length = int(insertion_length)
    
    # if there is a valid region length, check insertion length
    try:
        region_length = int(region_length) # as the lengths seem not be recognised as ints
        if insertion_length >= cutoff_length: length_score = 1
        elif insertion_length < cutoff_length: length_score = 0
        else:
            length_score = '-'
            print('Warning! ' + species_name + ' does not have a valid insertion length.')
        
    # if there is no valid region length, list as unknown
    except: length_score = '-'
    
    coloration_df.loc[c, 'insertion'] = length_score

#==============================================================================
# CHANGE NAMES OF COLUMNS
# as they should not contain spaces    
binary_df = coloration_df.rename(columns = {colour_names:'species_name', colour_column:'coloration'})
binary_df = binary_df.drop([tissue_column, 'length'], axis = 1) # don't need region lengths or tissue type any more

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

