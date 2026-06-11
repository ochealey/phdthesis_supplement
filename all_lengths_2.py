# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV or XLSX file containing a dataframe with columns including:
        - the region lengths to be summarised
        - a names variable by which to group lengths together before summarising. This is intended to be the species, 
            as the all_lengths_1 programs will sometimes put lengths from one species across multiple rows.
        - optionally, a column to exclude by, e.g. by order
        Any additional columns can be optionally excluded. Columns that are not designated as above or excluded will be 
            assumed to be region lengths and will crash the program if not a list of numbers.
    - an option to calculate a percentile to calculate for each set of region lengths
    - an option to calculate variance for each set of region lengths
    - an option to calculate coefficient of variation for each set of region lengths
    - an option to decide how to handle multiple entries, e.g. in the same species. Options are:
        - including all entries; essentially the same as not grouping lengths before the calculation
        - taking the mean of all entries
        - taking the median of all entries
        - taking the maximum value
        - taking the minimum value
    - optionally, an upper and lower bound above/below which to remove outliers
    - optionally, an upper and lower percentile above/below to remove outliers
    - CSV file containing a list of names, e.g. species names, to change or remove
    - an option to determine which, if any groups (e.g. orders) to exclude or include
        This allows only certain groups to be included or particular groups to be excluded.
To change inputs, see USER INPUTS section.

Then:
    - removes any species to be excluded and any outliers
    - calculates the total number of values for each set of region lengths
    - optionally calculates the percentile, variance and/or coefficient of variation for each set of region lengths


Outputs:
    - prints list in terminal of the number of values, and optionally percentile, variance and/or coefficient of 
        variation for each set of region lengths

"""

# IMPORTS
import pandas as pd
import numpy as np

#------------------------------------------------------------------------------
# USER INPUTS
# filepath of file containing region lengths
lengths_file = r''
# if an XLSX file, name of sheet in file containing species names
lengths_sheet = ''
# name of column containing tags used to group entries
tag_col = '' 
# name of column containing the groups to exclude by (optional)
group_col = '' 
# any columns that should be ignored - any not mentioned here or above will be assumed to contain lengths
# note that anything in this column *will* be ignored even if mentioned above
to_ignore = ['', ''] 

# percentile to calculate
# e.g. 75 for upper quartile; n/a for none
percentile = ''
variance = True # calculate variance? True/False
coeff_variation = True # calculate coefficient of variation?; True/False

# how to handle multiple entries (in the same column) for the same tag
# 'all' = just include all; 'mean' = use the mean; 'median' = use the median; 
# 'max' = include the highest value only; 'min' = include the lowest value only
mult_entry = ''

# numbers above and below which to consider an outlier and remove it
# can give an upper and lower bound
upper_bound = 0 # set as 'n/a' to ignore
lower_bound = 0 # set as 'n/a' to ignore

# percentile above and below which to consider an outlier and remove it
# can give an upper and lower bound
# Note that if outliers are removed (see above), this will be done BEFORE calculating percentiles
upper_per = 0 # set as 'n/a' to ignore
lower_per = 0 # set as 'n/a' to ignore

# file containing group names (e.g. species names) to change
# and to exclude (by leaving the column with the new name blank) - note, the column MUST be entirely blank
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
# set as 'n/a' to ignore
changes_file = r''
old_col = '' # name of column containing old names to change/exclude
new_col = '' # name of column containing new names - will exclude species if left blank

# exclusion criteria for groups
# include = will include groups in list; exclude = will exclude groups in list; ignore = ignore setting and use full dataframe
setting = '' 
# list of groups to include/exclude (optional)
groups_list = ['', '']

#------------------------------------------------------------------------------
# IMPORT DATA FRAMES
try:
    lengths_df = pd.read_csv(lengths_file)
except:
    try:
        lengths_df = pd.read_excel(lengths_file, lengths_sheet)
    except:
        print('File of lengths could not be loaded!')

# remove any columns to be ignored now
for t in to_ignore: lengths_df.drop(t, axis=1, inplace=True)

# if there is a changes file
# get list of species in changes file to be excluded
if changes_file != 'n/a':
    changes_df = pd.read_csv(changes_file)
    changes_df = changes_df[changes_df[new_col].isnull()]
    exclude_list = changes_df[old_col].tolist()
else: exclude_list = [] # otherwise the exclude list is blank

# FILTER SPECIES BY PHYLOGENY
# AND EXCLUDE SPECIES BASED ON THE CHANGES LIST WHERE NECESSARY
include = False
exclude = True

for p in range(0, len(lengths_df)):
    include = False
    exclude = False
    found = False
    tag_name = lengths_df.loc[p, tag_col]
    group_name = lengths_df.loc[p, group_col]
        
    for e in exclude_list:
        if e == tag_name: # skip species in the exclude list
            found = True
    
    if found == True: lengths_df.drop(p, inplace = True)
    
    if setting != 'ignore':
        # exclude based on the group column
        for g in groups_list:
            if setting == 'include' and (group_name == g):
                include = True
            elif setting == 'exclude' and (group_name == g):
                exclude = True
        
    if (setting == 'include' and include == False) or (setting == 'exclude' and exclude == True):
        lengths_df.drop(p, inplace=True)

# strip out anything that is not a number
for c in range(0, len(lengths_df.columns)):
    col_name = lengths_df.columns[c]
    if col_name == tag_col or col_name == group_col: continue
    lengths_df[col_name] = pd.to_numeric(lengths_df[col_name], errors="coerce")
    
    # remove outliers
    if upper_bound != 'n/a':
        lengths_df[col_name].where(lengths_df[col_name] <= upper_bound, np.NaN, inplace=True)
        
    if lower_bound != 'n/a':
        lengths_df[col_name].where(lengths_df[col_name] >= lower_bound, np.NaN, inplace=True)
    
#lengths_df.dropna(inplace=True)

# reset data frame index
lengths_df.reset_index(inplace=True)


#------------------------------------------------------------------------------
# CALCULATE PERCENTILE REGION LENGTH

# unless all entries should be included, go through and handle species with multiple entries
if mult_entry != 'all':
    lengths_df = lengths_df.groupby(tag_col).agg(mult_entry, numeric_only=True)

lengths_df.drop('index', axis=1, inplace=True)

# go through each column in the dataframe
for col in range(0, len(lengths_df.columns)):

    column_name = lengths_df.columns[col]
    
    # ignore the tag and order columns
    if column_name == tag_col or column_name == group_col: continue
    
    print(' ')
    print(column_name + ':')

    lengths_list = list(lengths_df[column_name])    
    cleaned_list = [x for x in lengths_list if x == x]
    
    # if set, remove any outliers above and below the percentile bounds
    if upper_per != 'n/a':
        chopped_list = [x for x in cleaned_list if x <= np.percentile(cleaned_list, upper_per)]
        cleaned_list = chopped_list
    if lower_per != 'n/a':
        chopped_list = [x for x in cleaned_list if x >= np.percentile(cleaned_list, lower_per)]
        cleaned_list = chopped_list

    print('n:', str(len(cleaned_list)))
    if percentile != 'n/a':
        percentile_length = np.percentile(cleaned_list, percentile)
        print(str(percentile) + ' Percentile: ' + str(percentile_length))
    if variance == True:
        var_value = np.var(cleaned_list)
        print('Variance: ' + str(var_value))
    if coeff_variation == True:
        cv_value = np.std(cleaned_list) / np.mean(cleaned_list)
        print('Coefficient of Variation: ' + str(cv_value))























