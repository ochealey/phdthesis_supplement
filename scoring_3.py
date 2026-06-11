# -*- coding: utf-8 -*-
"""
Takes as input:
    - a tab-separated file with columns, from left to right:
        - a list of species names
        - a list of the presence of red colouration, marked '1' when present
        - a list of the presence of large region length/insertion presence, marked '1' when present
        Essentially assumed to be the file produced in scoring_1 for BayesTraits, but any tab-separated file with a list of
            large region lengths/insertions in the third (and last) column, marked '1' when present, should theoretically work
To change inputs, see USER INPUTS section.

Then:
    - counts up the number of insertions marked as present
    
Outputs:
    - prints in terminal the total number of species and the number of those with an insertion

"""

import pandas as pd
import os

#------------------------------------------------------------------------------
# USER INPUTS

# filepath of tab-separated file containing information on insertion presence
tab_file = r''
# name of column containing species names
species_column = ''
# name of column containing information on species colouration
colour_column = ''
# name of column containing information on insertion presence
# insertion presence should be given as '1'
insertion_column = ''

#------------------------------------------------------------------------------
# READ IN TRAITS FILE TO DATAFRAME
tab_df = pd.read_csv(tab_file, sep='\t', header=None, names = [species_column, colour_column, insertion_column])

#------------------------------------------------------------------------------
# COUNT UP ALL SPECIES WITH AN INSERTION
# ie those with a '1' in the insertion column

insertion_counter = 0

for i in range(0, len(tab_df)):
    
    if tab_df.loc[i, insertion_column] == '1':
        insertion_counter +=1

#------------------------------------------------------------------------------
# OUTPUT
# total number of species, ie length of dataset, and number of species with an insertion
print('File: ' + os.path.basename(tab_file))
print('Total Species in Dataset: ' + str(len(tab_df)))
print('Total Species with Insertion in Dataset: ' + str(insertion_counter))