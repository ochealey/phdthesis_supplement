# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV or XLSX file containing a list of the names of all species to check against (reference list)
        It is expected that any names in the test file NOT in this file are an error, but that additional names may be in 
        this file that are not in the test file.
    - CSV file containing a list of the names to be tested (test list)
    - the separators between genus & species name (e.g. space, _) in the test & reference list
To change inputs, see USER INPUTS section.

Then:
    - optionally, converts all names to have the same separator between genus & species name
    - checks that all names in the test list are found in the reference list

Outputs:
    - prints list in terminal of any names in the test list not found in the reference list

"""

import pandas as pd

#==============================================================================
# USER INPUTS

# filepath for CSV or XLSX file containing species names to compare against
species_file = r''
# file extension for CSV or XLSX file containing species names to compare against ('csv' or 'excel')
spfile_type = ''
# name of column containing species names
species_column = ''

# separator between genus & species name in file containing species names to compare against
species_separator = ' '

# filepath for CSV file containing list of names to test
test_file = r''
# separator between genus & species name in test file
test_separator = ' '
# name of column containing names to test
test_column = ''

#==============================================================================
# READ IN FILES to dataframes
if spfile_type == 'excel':
    species_names = pd.read_excel(species_file, 'Aves', usecols=[species_column])
elif spfile_type == 'csv':
    species_names = pd.read_csv(species_file)

test_df = pd.read_csv(test_file)

#==============================================================================
# GET LIST OF SPECIES NAMES FROM TEST AND SPECIES FILES
species_column = list(species_names[species_column])
test_column = list(test_df[test_column])

#==============================================================================
# CHECK TEST NAMES AGAINST SPECIES NAMES
# and flag up any test names that are not found in the species names list

# check if the two names are separated by the same symbol
separator_equal = False
if species_separator == test_separator: separator_equal = True

# go through the test names list
for t in test_column:
    
    name_found = False
    
    # if the separators are different
    # then swap out the test and species separators
    if separator_equal == False:
        testname_adj = species_separator.join(t.split(test_separator))
    else: testname_adj = t
    
    # then search for the test name in the species names list
    for s in species_column:
        if testname_adj == s: 
            name_found = True
    
    # if the name is not found, print an error message
    if name_found == False:
        print('Error! Species name ' + t + ' is incorrect. Please review.')
















