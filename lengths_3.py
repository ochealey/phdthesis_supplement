# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - a folder containing all AND ONLY FASTA files of the sequences to be analysed.
        NOTE: sequence names are assumed to be of the form '>XXX XXXX genus species ...'
        NOTE: unknown nucleotides are assumed to be designated with 'N'
    - a threshold value at or above which a (continuous) length of unknown nucleotides will be included in the count
        NOTE: strings of unknown nucleotides below this value will be ignored
    - CSV file containing a list of all region lengths
    - a threshold value: if removing all unknown nucleotides found within a sequence would cause the region length to drop below
        this value, the species will be marked
        NOTE: this was not used in the final analysis
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - finds all files in the given folder
    - for each file, goes through each (FASTA) sequence in the file and records the number of unknown nucleotides in strings
        at or above the given threshold value, and the species name
    - adds the total number of unknown nucleotides from these strings to produce a total number
    - checks if removing these nucleotides from the total region length would drop it below a given threshold value
    - calculates the percentage of the region length covered by unknown nucleotides
    
Outputs:
    - CSV file with the following information:
        - name of the species that the sequence is taken from 
        - the total length of the region, based on the list of region lengths given
        - the total length of unknown nucleotides
        - the percentage of the region length covered by those nucleotides
            NOTE: as these sequences (if produced by the lengths_2 programs) include the flanking exons and the region lengths
                (if produced by the all_lengths_1 or lengths_1 programs) do not, this may not be accurate if unknown nucleotides
                are present in the exons themselves
        - the number of strings of unknown nucleotides found
        - the average length of the strings of unknown nucleotides, and the standard deviation (STD) of string length
        - a list of the lengths of all strings found in that sequence

"""

# IMPORTS

import os
import numpy as np
import pandas as pd

#----------------------------------------------------------------
# USER INPUTS

# filepath of folder containing all AND ONLY the relevant sequences
top_filepath = r''

# threshold at or above which a length of Ns will be included
n_threshold = 0

# filepath for CSV file containing region lengths
lengths_file = r''
# name of column containing species names
length_names = ''
# name of column containing region lengths
lengths_column = ''

# threshold value - if removing all Ns within sequence would cause region length to drop below this value
# the species will be marked
length_threshold = 0 # bp

# filepath of folder to put output file
output_folder = r''

#----------------------------------------------------------------
all_files = [file_path for _, _, file_path in os.walk(top_filepath)]
file_names = all_files[0] #to get a list instead of a list of lists

lengths_df = pd.read_csv(lengths_file)

#----------------------------------------------------------------
# CREATE LISTS FOR DATA FRAME

names_list = []
length_list = []
totaln_list = []
percent_list = []
number_list = []
average_list = []
std_list = []
strings_list = []
threshold_list = []

#----------------------------------------------------------------
# GET INFORMATION FROM SEQUENCES

for f in file_names: 
    
    filename_ofinterest = os.path.join(top_filepath, f)
    
    # get sequences from FASTA file
    sequences = []
    
    with open(filename_ofinterest) as t:
        
        lines = t.readlines()
        
        for l in range(1, len(lines), 3):
            sequences.append(lines[l])
        
        # for each sequence
        for s in sequences:
            seq_ofint = s.replace('\n', '') # get rid of any new line breaks
            
            species_name = ' '.join(f.strip().split()[3:5]) # add the species name
            names_list.append(species_name)
            
            n_list = []
            counter = 0
            total_counter = 0
            
            # go through the sequence and record all strings of Ns longer than the thresholds
            for nt in seq_ofint:
                
                if nt == 'N': counter += 1 # if the next nucleotide is an N, then add one to the counter
                
                else: # if the next nucleotide is not an N
                    if counter >= n_threshold: 
                        n_list.append(counter) # add the previous N string to the counter if it is long enough
                        total_counter = total_counter + counter # and add the string to the total length
                    counter = 0 # and set the counter back to zero
              
            # after looking through the whole sequence, add the list of N lengths and total length to the data frame
            if len(n_list) == 0: strings_list.append('n/a')
            else: strings_list.append(n_list)
            totaln_list.append(total_counter)
            
            # get the number, average length and std of the length and add to respective lists
            number_list.append(len(n_list))
            
            if len(n_list) == 0: average_list.append('n/a')
            else:
                average_ns = np.average(n_list)
                average_list.append(average_ns)
            
            if len(n_list) == 0: std_list.append('n/a')
            else:
                std_ns = np.std(n_list)
                std_list.append(std_ns)
              
            # get the total sequence length from the lengths file specified earlier
            total_length = 0
            
            for r in range(0, len(lengths_df)):
                if lengths_df.loc[r, length_names] == species_name:
                    total_length = lengths_df.loc[r, lengths_column]
                    length_list.append(total_length)
                    break
            
            # calculate the % of Ns in the sequence & whether the threshold will be passed and add to respective lists
            percent_ns = total_counter / total_length * 100
            percent_list.append(percent_ns)
            
            if total_length < length_threshold: threshold_list.append('FALSE') # if the total length is already < threshold, it can never cross it
            else:                
                min_length = total_length - total_counter # otherwise, calculate the minimum length (ie if all Ns are removed)
                if min_length < length_threshold: threshold_list.append('TRUE') # the threshold will only be crossed if this min length is < threshold
                elif min_length > length_threshold: threshold_list.append('FALSE')
                else: threshold_list.append('N/A')
        
        #----------------------------------------------------------------
# CREATE FINAL DATA FRAME

threshold_name = 'Drops Below Threshold (' + str(length_threshold) + ')'
ns_dict = {'Species Name':names_list, 'Region Length':length_list, 'Total Length of Ns':totaln_list, '% of Total Length':percent_list,
           'Number of Strings':number_list, 'Average String Length':average_list, 'STD of String Length':std_list, 'All N Strings':strings_list,
           threshold_name:threshold_list}

ns_df = pd.DataFrame(ns_dict)

new_name = ''
while new_name.strip().split('.')[-1] != 'csv':
    print('What would you like to call your output (must be a .csv file)?')
    new_name = input()
df_filepath = os.path.join(output_folder, new_name)

# create file containing final text
ns_df.to_csv(df_filepath, index = False)


