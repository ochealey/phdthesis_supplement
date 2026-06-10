# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing the output produced by RepeatMasker of search for repetitive elements AND an additional column containing
        further information on the type of repeat
        NOTE: RepeatMasker does not produce this file as XLSX. To produce it, convert the .out to an XLSX file, and ensure there is only 
            one header row at the top of the file.
        NOTE: the additional column was used to add transposable element type, but could theoretically be used for other groupings. This
            column is not produced by RepeatMasker and must be manually added.
    - a list of names of repeat types of interest
        Hits matching the given values will be collated and the number and % (see below) given for each sequence.
        NOTE: these values are searched for in the ADDITIONAL column (repeat_col)
        NOTE: only values that match the full cell exactly will be recognised
    - CSV file containing (N-adjusted) lengths for each sequence
    - optionally, XLSX file containing information on species' phylogenetic groups (e.g. orders, families)
        NOTE: this is only required if filtering by phylogenetic group
        NOTE: to use this, the start of each sequence must be 'genus_species_'; otherwise the program cannot match the species and 
            sequences
    - optionally, a repeat type to filter by
        Only the chosen repeat type will be included in the analysis.
        NOTE: filtering is done against the information on repeat type provided by RepeatMasker (type_col), NOT the additional column
        NOTE: only repeat types that match the full cell exactly will be recognised
        NOTE: set as 'ignore' to ignore
    - optionally, a list of groups (e.g. families, orders) to include
        Only the chosen groups will be included in the analysis.
        NOTE: all groups that do not match the full cell exactly will be excluded.
        NOTE: set as 'ignore' to ignore
    - location and name of the output file
To change inputs, see USER INPUTS section.

Then:
    - filters all results by repeat type and phylogenetic group if requested
    - for each sequence, calculates:
        - the (%) coverage by repetitive elements
        - the number of hits by repetitive elements
        - the number of unique hits by repetitive elements (i.e. where each repetitive element is only counted once per sequence)
        - the number of hits by the repeat(s) of interest
        - the percentage of hits (for that sequence) that are the repeat(s) of interest (compared to all hits)
        - the number of unique hits by the repeat(s) of interest
        - the percentage of unique hits (for that sequence) that are the repeat(s) of interest (compared to all unique hits)
        
Outputs:
    - an XLSX file with a table containing the following information, for each sequence:
        - length of the sequence, including Ns ('Query Length')
        - N-adjusted length of the sequence ('N-Adjusted Length')
        - coverage of the sequence by repetitive elements ('Query Coverage')
        - percentage coverage of the sequence, using length including Ns ('% Coverage')
        - percentage coverage of the sequence, using N-adjusted length ('N-Adjusted % Coverage')
        - number of hits by repetitive elements ('Hit #')
        - number of unique hits by repetitive elements (i.e. where each repetitive element is only counted once per sequence; 
            'Unique Hit #')
        - list of all repetitive elements with hits in the sequence ('Unique Hits')
        - number of hits by the repeat(s) of interest ('Repeat #')
        - percentage of hits that are the repeat(s) of interest (compared to all hits; 'Repeat %')
        - number of unique hits by the repeat(s) of interest ('Unique Repeat #')
        - percentage of unique hits that are the repeat(s) of interest (compared to all unique hits; 'Unique Repeat %')

"""

#==============================================================================
# IMPORTS

from datetime import datetime
import os
import pandas as pd
import re

#==============================================================================
#==============================================================================
# USER INPUTS

# filepath (without filename) for XLSX file of RepeatMasker output of search for repetitive elements
te_filepath = r''
# filename of XLSX file of RepeatMasker output of search for repetitive elements
te_file = ''
# name of sheet in file containing RepeatMasker output
te_sheet = ''
# name of column containing the sequence names
query_col = ''
# name of column containing the start point in the sequence (i.e. where in the sequence the repetitive element starts)
qstart_col = ''
# name of column containing the end point in the sequence (i.e. where in the sequence the repetitive element ends)
qend_col = ''
# name of column containing the length of sequence left after the repetitive element
qleft_col = ''
# name of column containing the repetitive element names
hit_col = ''
# name of column containing the repeat type (e.g. 'Simple_repeat') (optional)
type_col = ''

# name of column containing further information on the type of repeat, e.g. transposable element type
# this column is not produced by RepeatMasker and must be manually added!
repeat_col = ''
# list of names of repeats of interest in the added column, e.g. 'ERV'
repeat_ofinterest = ['']


# filepath (without filename) for CSV file containing (N-adjusted) lengths for each sequence
nlength_filepath = r''
# filename of CSV file containing (N-adjusted) lengths for each sequence
nlength_filename = ''
# name of column containing the sequence names
nquery_col = ''
# name of column containing N-adjusted lengths
nlength_col = ''

# filepath (without filename) of XLSX file containing information on species phylogeny (optional)
info_filepath = r''
# filename of XLSX file containing information on species phylogeny (optional)
info_filename = ''
# name of sheet in file containing information on species phylogeny (optional)
info_sheet = ''
# name of column containing species names
species_col = ''
# name of column containing phylogenetic groups (e.g. orders, families)
phylogeny_col = ''

# repeat type (i.e. value in type_col) to filter by
# only the given repeat type will be included in the analyses
filter_repeattype = '' # put 'ignore' to ignore

# list of groups (i.e. values in phylogeny_col) to include
filter_phylogeny = ['', ''] # put 'ignore' (NOT in list) to ignore and include all sequences

# filepath of folder to put output file
output_folder = r''
# filename of output file; date will also be added to end
output_basename = ''

#==============================================================================
# READ IN FILES

# only include type_col & phylogeny_col if those values have been requested
columns_touse = [query_col, qstart_col, qend_col, qleft_col, hit_col, repeat_col]
if filter_repeattype != 'ignore': columns_touse.append(type_col)
if filter_phylogeny != 'ignore': 
    info_df = pd.read_excel(os.path.join(info_filepath, info_filename), info_sheet, usecols=[species_col, phylogeny_col])


te_df = pd.read_excel(os.path.join(te_filepath, te_file), te_sheet, usecols=columns_touse)
nlength_df = pd.read_csv(os.path.join(nlength_filepath, nlength_filename), usecols =[nquery_col, nlength_col])

#==============================================================================
# FILTER BY REPEAT TYPE AND PHYLOGENY if requested

if filter_repeattype != 'ignore':
    te_df = te_df[te_df[type_col]==filter_repeattype]
  
if filter_phylogeny != 'ignore':
    
    te_df['Group'] = ''
    
    for a in te_df.index:
        
        # get current sequence and convert to species
        # assuming start of sequence name is genus_species
        current_sequence = te_df.loc[a, query_col]
        current_species = ' '.join(current_sequence.strip().split('_')[0:2])
                
        for b in info_df.index:
            
            # find the species matching the coloration and add to TFBS database
            if current_species == info_df.loc[b, species_col]:
                te_df.loc[a, 'Group'] = info_df.loc[b, phylogeny_col]
                break
    
    te_df = te_df[te_df['Group'].isin(filter_phylogeny)]
    te_df.reset_index(inplace=True)

#==============================================================================
# CREATE START OF OUTPUT DATAFRAME

summary_dict = {query_col:te_df[query_col].unique(), 'Query Length':0, 'N-Adjusted Length':0, 
                'Query Coverage':0, '% Coverage':float(0), 'N-Adjusted % Coverage':float(0),  
                'Hit #':0, 'Unique Hit #':0, 'Unique Hits':'n/a', 'Repeat #':'n/a',
                'Repeat %':'n/a'}
summary_df = pd.DataFrame.from_dict(summary_dict)

#==============================================================================
# CALCULATE QUERY LENGTHS

# only need to calculate this once for each query
grouped_df = te_df.groupby(query_col).first()

for g in grouped_df.index:
    
    # length is the query end bp + what is left in the sequence
    current_length = grouped_df.loc[g, qend_col] - grouped_df.loc[g, qleft_col]

#==============================================================================
# GET N-ADJUSTED LENGTH

    for n in nlength_df.index:
        if nlength_df.loc[n, nquery_col] == g:
            current_nlength = nlength_df.loc[n, nlength_col]
            
#==============================================================================
# CALCULATE TRANSPOSABLE ELEMENT COVERAGE
    
    insertion_df = te_df[te_df[query_col]==g]
    insertion_df.reset_index(inplace=True)
    
    start_bp = 'n/a'
    end_bp = 0
    total_coverage = 0
    
    # check if start and end of each sequence overlap
    for i in insertion_df.index:
        
        # add start if it has been reset on the previous iteration
        if start_bp == 'n/a': start_bp = insertion_df.loc[i, qstart_col]
        
        current_end = insertion_df.loc[i, qend_col]
        
        # if this is the last TE hit, 
        if i == len(insertion_df) - 1:
            
            # calculate the final TE coverage
            if end_bp < current_end: end_bp = current_end
            current_coverage = end_bp - start_bp + 1
            total_coverage = total_coverage + current_coverage
            continue
            
        # otherwise find the start of the next hit
        else:
            next_start = insertion_df.loc[(i+1), qstart_col]
        
        # if they do overlap and the end of the current TE is larger than the current end base pair
        # replace the previous end bp with that end bp and continue
        if end_bp < current_end: end_bp = current_end
        
        # if they do not overlap, add the current coverage to the total coverage and continue
        # with the start and end bp replaced with zero again 
        if end_bp < next_start:
            
            current_coverage = end_bp - start_bp + 1
            total_coverage = total_coverage + current_coverage
            start_bp = 'n/a'
            end_bp = 0
   
    # find correct query in summary dataframe and add
    for s in summary_df.index:
        
        if summary_df.loc[s, query_col] == g:
            
            summary_df.loc[s, 'Query Length'] = current_length
            summary_df.loc[s, 'N-Adjusted Length'] = current_nlength
            summary_df.loc[s, 'Query Coverage'] = total_coverage  
            summary_df.loc[s, '% Coverage'] = total_coverage / current_length * 100
            summary_df.loc[s, 'N-Adjusted % Coverage'] = total_coverage / current_nlength * 100
 
#==============================================================================
# CALCULATE NUMBER OF TEs PER QUERY

            summary_df.loc[s, 'Hit #'] = len(insertion_df)
            summary_df.loc[s, 'Unique Hit #'] = len(insertion_df[hit_col].unique())
            summary_df.at[s, 'Unique Hits'] = insertion_df[hit_col].unique()
            
            interesting_repeats = insertion_df[repeat_col].isin(repeat_ofinterest)
            repeat_df = insertion_df[interesting_repeats]
            summary_df.loc[s, 'Repeat #'] = len(repeat_df)
            summary_df.loc[s, 'Repeat %'] = len(repeat_df) / len(insertion_df) * 100
            summary_df.loc[s, 'Unique Repeat #'] = len(repeat_df[hit_col].unique())
            summary_df.loc[s, 'Unique Repeat %'] = len(repeat_df[hit_col].unique()) / len(insertion_df[hit_col].unique()) * 100
            
            
            break

#==============================================================================
# OUTPUT DATAFRAME

output_name = output_basename + ' ' + datetime.now().strftime('%y%m%d') + '.xlsx'

summary_df.to_excel(os.path.join(output_name), index=False)
    
    


























