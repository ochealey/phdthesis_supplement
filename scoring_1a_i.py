# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV file containing a list of region lengths
        NOTE: missing lengths will be ignored
    - CSV file containing a list of names, e.g. species names, to change or remove
        NOTE: this can be ignored by leaving blank, but must be given
    - XLSX file containing a dataframe of information on species phylogenetic groups, with columns including:
        - a list of all species names
        - the orders of all species
        - the families of all species
        NOTE: if not filtering by phylogenetic group, this can be left blank, but must be given
    - the percentile to calculate
        For example, give '75' for the 75th percentile.
    - an option to determine which, if any, groups (e.g. orders) to exclude or include
        This allows only certain groups to be included or particular groups to be excluded.
To change inputs, see USER INPUTS section.

Then:
    - removes or changes any names as requested, and excludes or includes only species of particular groups if requested
    - removes any missing values
    - calculates the requested percentile

Outputs:
    - prints in terminal the requested percentile value

"""

#===============================================================================================
# IMPORTS
import pandas as pd
import numpy as np

#===============================================================================================
# USER INPUTS

# filepath of CSV file containing a list of region lengths
length_file = r''
# name of column containing species names
length_names = ''
# name of column containing region lengths
lengths_column = ''

# filepath of CSV file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
changes_file = r''
old_column = '' # name of column containing old names to change/exclude
new_column = '' # name of column containing new names - will exclude species if left blank

# filepath of XLSX file containing information on species phylogenetic groups
phylogeny_file = r''
# name of sheet in file containing species information
phylogeny_sheet = ''
# name of column containing species names
phylogeny_names = ''
# name of column containing orders
order_column = ''
# name of column containing families
family_column = ''

# percentile boundary to calculate, e.g. 90% for 90th percentile
percentile = 0

# exclusion criteria for groups (i.e. values in order_column or family_column)
# 'include' = will include groups in list; 'exclude' = will exclude groups in list; 'ignore' = ignore setting and use full dataframe
setting = ''
# list of groups to include/exclude (optional)
groups_list = ['']

#===============================================================================================
# IMPORT DATA FRAMES
prelength_df = pd.read_csv(length_file)
phylogeny_df = pd.read_excel(phylogeny_file, phylogeny_sheet, usecols=[phylogeny_names, order_column, family_column])
changes_df = pd.read_csv(changes_file)
changes_df = changes_df[changes_df[new_column].isnull()]
exclude_list = changes_df[old_column].tolist()

#===============================================================================================
# FILTER SPECIES BY PHYLOGENY
# AND EXCLUDE SPECIES BASED ON THE CHANGES LIST WHERE NECESSARY
binomialname_list = []
regionlength_list = []
include = False
exclude = True

for p in range(0, len(prelength_df)):
    include = False
    exclude = False
    found = False
    species_name = prelength_df.loc[p, length_names]
        
    for e in exclude_list:
        if e == species_name: # skip species in the exclude list
            found = True
    
    if found == True: continue
    
    if setting != 'ignore':
        # exclude based on phylogeny
        for h in range(0, len(phylogeny_df)):
            
            possible_name = phylogeny_df.loc[h, phylogeny_names]
            
            if possible_name == species_name:
                
                order = phylogeny_df.loc[h, order_column]
                family = phylogeny_df.loc[h, family_column]
                
                
                for g in groups_list:
                    if setting == 'include' and (order == g or family == g):
                        include = True
                    elif setting == 'exclude' and (order == g or family == g):
                        exclude = True
        
    if setting == 'ignore' or (setting == 'include' and include == True) or (setting == 'exclude' and exclude == False):
        binomialname_list.append(species_name)
        regionlength_list.append(prelength_df.loc[p, lengths_column])
    
length_dict = {length_names:binomialname_list, lengths_column:regionlength_list}        
length_df = pd.DataFrame(length_dict)   

#===============================================================================================
# CALCULATE PERCENTILE REGION LENGTH
length_list = length_df[lengths_column].dropna().tolist()
quartile_length = np.percentile(length_list, percentile)
print(quartile_length)