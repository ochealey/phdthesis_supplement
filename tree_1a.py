# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - TXT, tab-delimited file containing a list of the names of all species
        NOTE: the names are therefore assumed to be of the format 'genus_species'.
        NOTE: the tab-separated traits file produced for use in BayesTraits by the 'scoring_1' programs is suitable for this
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - converts all species names from format 'genus_species' to 'genus species'

Outputs:
    - a CSV table of the list of converted species names

"""

# IMPORTS
import pandas as pd
import os

#------------------------------------------------------------------------------
# USER INPUTS

# filepath for TXT file containing species names
species_file = r''
# name of column containing species names
names_column = ''

# filepath of folder to put output file
output_folder = r''

#------------------------------------------------------------------------------
# INPUT COLUMN OF SPECIES NAMES
original_df = pd.read_table(species_file, names = [names_column])

#------------------------------------------------------------------------------
# CHANGE TO BE SUITABLE FOR BIRDTREE
new_names = []

for o in range(0, len(original_df)):
    current_species = original_df.loc[o, names_column]
    new_species = current_species.replace('_', ' ')
    new_names.append(new_species)

#------------------------------------------------------------------------------
# EXPORT NEW COLUMN OF SPECIES NAMES
new_dict = {names_column:new_names}
new_df = pd.DataFrame(new_dict)

#ask for input for name of output file
df_name = ''
while df_name.strip().split('.')[-1] != 'csv':
    print('What would you like to call your output (must be a CSV file)?')
    df_name = input()
df_filepath = os.path.join(output_folder)

# create CSV file containing final dataframe
new_df.to_csv(df_filepath, index = False)
