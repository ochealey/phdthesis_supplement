# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - TXT file containing the output of the maximum likelihood analysis run in BayesTraits for a model
        NOTE: this must be run manually in BayesTraits - see the BayesTraits manual for more information
To change inputs, see USER INPUTS section.

Then:
    - determines if the model is a Discrete (independent or dependent) or Multistate model
    - finds the minimum and maximum value for each prior across the maximum likelihood analysis

Outputs:
    - prints table in terminal of the minimum and maximum values for each prior found in the maximum likelihood analysis

"""

import os
import pandas as pd

#==============================================================================
# USER INPUTS

# filepath (without filename) for TXT file produced by BayesTraits as output of maximum likelihood analysis
ML_filepath = r''
# filename of TXT produced by BayesTraits as output of maximum likelihood analysis
ML_filename = r''

#==============================================================================

ML_filetotal = os.path.join(ML_filepath, ML_filename)

ML_file = open(ML_filetotal, 'r')
lines = ML_file.readlines()

var1_list = []
var2_list = []
var3_list = []
var4_list = []
mins = []
maxes = []

# determine if this is the dependent or independent model analysis
if lines[1] == 'Model:                           Discrete: Dependent\n':

    q31_list = []
    q34_list = []
    q42_list = []
    q43_list = []
    
    if lines[38].startswith('Tree No\tLh'):
        for l in range(39, len(lines)):
            
            values = lines[l].split('\t')
            var1_list.append(float(values[2]))
            var2_list.append(float(values[3]))
            var3_list.append(float(values[4]))
            var4_list.append(float(values[5]))
            q31_list.append(float(values[6]))
            q34_list.append(float(values[7]))
            q42_list.append(float(values[8]))
            q43_list.append(float(values[9]))
        
    else: print('Error! File formatted incorrectly.')
    
    names = ['q12', 'q13', 'q21', 'q24', 'q31', 'q34', 'q42', 'q43']
    
    for li in [var1_list, var2_list, var3_list, var4_list, q31_list, q34_list, q42_list, q43_list]:
        mins.append(min(li))
        maxes.append(max(li))

elif lines[1] == 'Model:                           Discrete: Independent\n':
    
    if lines[34].startswith('Tree No\tLh'):
        for l in range(35, len(lines)):
            
            values = lines[l].split('\t')
            var1_list.append(float(values[2]))
            var2_list.append(float(values[3]))
            var3_list.append(float(values[4]))
            var4_list.append(float(values[5]))
        
    else: print('Error! File formatted incorrectly.')
    
    names = ['alpha1', 'beta1', 'alpha2', 'beta2']
    
    for li in [var1_list, var2_list, var3_list, var4_list]:
        mins.append(min(li))
        maxes.append(max(li))

elif lines[1] == 'Model:                           MultiState\n':
    
    if lines[32].startswith('Tree No\tLh'):
        for l in range(33, len(lines)):
            
            values = lines[l].split('\t')
            var1_list.append(float(values[2]))
            var2_list.append(float(values[3]))
        
    else: print('Error! File formatted incorrectly.')
    
    names = ['q01', 'q10']
    
    for li in [var1_list, var2_list]:
        mins.append(min(li))
        maxes.append(max(li))

else: print('Error! File formatted incorrectly.')

results_dict = {'Parameter':names, 'Minimum':mins, 'Maximum':maxes}
results_df = pd.DataFrame(results_dict)
print(results_df)
