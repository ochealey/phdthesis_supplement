# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - a list of TXT stones files produced by BayesTraits, containing log marginal likelihoods
        NOTE: the filepaths and filenames are given in separate lists. The order of the two lists MUST match up, i.e. the first filepath must match
            the first filename, the second filepath the second filename etc.
        NOTE: stones files not directly taken from BayesTraits have not been tested and may crash the program
To change inputs, see USER INPUTS section.

Then:
    - finds each of the files and extracts the log marginal likelihood
        NOTE: a warning will be given if a file could not be found
    - calculates the mean and standard deviation of the log marginal likelihoods

Outputs:
    - prints in terminal:
        - the log marginal likelihood for each individual file
        - the average (mean) and standard deviation (STD) of the log marginal likelihoods across all files

"""

import numpy as np
import os

#==============================================================================
# USER INPUTS

# list of filepaths (without filenames) of files containing the log marginal likelihoods to extract
lml_folders = [r'', 
               r'']
# list of filenames of files containing the log marginal likelihoods to extract
# these MUST be in the same order as the filepaths!
lml_names = ['', '']

#==============================================================================
# FIND DOCUMENTS

lml_paths = []

for f in range(0, len(lml_folders)):
    
    current_path = os.path.join(lml_folders[f], lml_names[f])
    
    lml_paths.append(current_path)
    
#==============================================================================
# GET LOG MARGINAL LIKELIHOODS
lml_values = []

for p in range(0, len(lml_paths)):
    
    with open(lml_paths[p]) as doc: 
        lines = doc.readlines()
        lml_line = lines[-1]

        # check line is correct (should be final one)        
        if lml_line.startswith('Log marginal likelihood:'):
            
            # then add the values
            this_lml = lml_line.split('\t')[1]
            this_lml = float(this_lml.replace('\n', ''))
            
            lml_values.append(this_lml)
            
        else: print('Error! Could not find log marginal likelihood for ', lml_paths[p], '!')



# CALCULATE AVERAGE AND STANDARD DEVIATION
average_lml = np.average(lml_values)
std_lml = np.std(lml_values)

# OUTPUT
for c in range(0, len(lml_paths)):
    print(lml_names[c] + ': LML: ' + str(lml_values[c]))

print('Average LML: ' + str(average_lml))
print('LML STD: ' + str(std_lml))








