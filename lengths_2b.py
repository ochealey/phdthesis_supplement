# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV file containing a dataframe of instructions for retrieving sequences from Entrez, with columns including:
        - the names of the files to save each sequence in
            NOTE: the current date will be added to each name
        - the FASTA sequence names
        - the sequence IDs (as in Genbank)
        - the strand alignments (Plus/Plus and Plus/Minus OR P/P and P/M)
        - the start and end base pair of the sequence within the sequence ID given that should be retrieved
            For example, start_bp = 1 and end_bp = 200 would retrieve the first 200bp of the sequence
    - global variables (email, tool & api key) for Entrez - see Entrez for further information on this.
    - a folder to put the output files
To change inputs, see USER INPUTS section.

Then:
    - given the instructions provided for each sequence, retrieves the requested section of the requested sequence from Entrez
    - checks if the sequence length matches the expected sequence length and warns if not, or if no sequence was returned
        NOTE: if e.g. the end bp requested is past the end of the sequence, Entrez will return everything up to the end of the
            sequence without warning, but a warning should be thrown by the program
    - saves the sequence(s) for each report in individual FASTA files
        NOTE: sequences with the same file name given will be put in the same file.

Outputs:
    - individual FASTA files (.txt) containing the sequences requested

"""

################################################################
### IMPORTS

import pandas as pd
import os
import re
import sys

from Bio import Entrez
from datetime import date

#==============================================================================
# CONVERT AN INTEGER TO A ROMAN NUMERAL
# adapted from function by Paul M. Winkler in Ascher, D., & Martelli, A. (2002). Python Cookbook. O’Reilly Media, Inc.

def convertToRoman(input):

    if not isinstance(input, type(1)):
        raise TypeError("expected integer, got ", type(input))
    if not 0 < input < 4000:
        raise (ValueError, "Argument must be between 1 and 3999")
    ints = (1000, 900,  500, 400, 100,  90, 50,  40, 10,  9,   5,  4,   1)
    nums = ('M',  'CM', 'D', 'CD','C', 'XC','L','XL','X','IX','V','IV','I')
    result = []
    
    for i in range(len(ints)):
        count = int(input / ints[i])
        result.append(nums[i] * count)
        input -= ints[i] * count
    return ''.join(result)

#==============================================================================
# saves Entrez sequence to a given document so it doesn't keep loading from Entrez
# returns with correct FASTA name and blank line at the bottom
# optionally checks sequence against an expected length

def tempSeqStorage(stored_seq, fasta_name, temp_doc = 'temp_doc.txt', exp_length = 0):

    # print warning if current sequence is empty
    if stored_seq == None or stored_seq == '':
        print('Warning! Sequence ' + fasta_name + ' could not be retrieved from Entrez.')
        return(None)

    # save sequence to a temporary file
    # so it doesn't keep loading from Entrez
    temp_seq = open(temp_doc, 'w')
    temp_seq.write(stored_seq)
    temp_seq.close()
    
    # then load the file and remove the first line
    current_record = open(temp_doc, 'r')
    intron_lines = current_record.readlines()[1:] # remove first line, ie sequence header
    current_record.close()
    
    new_seq= ''    
    # remove line breaks and create one long sesquence
    for line in intron_lines:
        final_line = line.replace('\n', '').replace('\r', '')
        new_seq = new_seq + final_line
        
    # if given, check against expected length
    # and print a warning if they do not match
    if exp_length > 0:
        if len(new_seq) != exp_length:
            print('Warning! Expected sequence length ' + str(exp_length) + ' for sequence "' + fasta_name + '", but retrieved sequence of length ' + str(len(new_seq)) + '.')
    
    # add new name as given by user               
    new_des = '>' + fasta_name + '\n'
    new_seq = new_des + new_seq
    
    # finally, add a blank line between sequences
    new_seq = new_seq + '\n' + '\n'
    
    return(new_seq)
    
#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS

# CSV data table with (for each sequence):
    # file name & FASTA sequence name (if the same for multiple sequences, will be aggregated)
    # sequence ID, strand (Plus/Plus or Plus/Minus), start & end
# filepath (without filename) of file containing manual instructions for retrieval
retrieval_filepath = r''
# filename of file containing manual instructions for retrieval
retrieval_filename = ''
# name of column containing the names to call the final files (date will be added to this)
file_col = ''
# name of column containing the names to call the FASTA sequences
fasta_col = ''
# name of column containing the sequence IDs (as in Genbank)
id_col = ''
# name of column containing the strand alignment (Plus/Plus and Plus/Minus OR P/P and P/M)
strand_col = ''
# name of column containing the start bp within the full sequence
start_col = ''
# name of column containing the end bp within the full sequence
end_col = ''

# global variables for Entrez
Entrez.email = ''
Entrez.tool = ''
Entrez.api_key = ''

# filepath of directory to add files to
file_dir = r''

#==============================================================================
# set working directory to relevant directory
os.chdir(file_dir)

# get date
file_dates = date.today().strftime('%y%m%d')

#==============================================================================
# GET DATA FRAME WITIH RETRIEVAL INFORMATION

retrieval_file = os.path.join(retrieval_filepath, retrieval_filename)
retrieval_df = pd.read_csv(retrieval_file)

# change strand information to an Entrez-readable format
retrieval_df[strand_col].replace('Plus/Plus', 1, inplace=True)
retrieval_df[strand_col].replace('Plus/Minus', 2, inplace=True)
retrieval_df[strand_col].replace('P/P', 1, inplace=True)
retrieval_df[strand_col].replace('P/M', 2, inplace=True)

# and check that all strand start & end values are in the right order
for r in range(0, len(retrieval_df)):
    if retrieval_df.loc[r, start_col] > retrieval_df.loc[r, end_col]:
        print('The start and end values for ' + retrieval_df.loc[r, fasta_col] + ' are in the wrong order. Please review the data frame and try again.')
        sys.exit()

#==============================================================================
# GET SEQUENCES FROM ENTREZ

for f in retrieval_df[file_col].unique():
    
    # get all FASTA sequences to go in this file
    currentfile_df = retrieval_df[retrieval_df[file_col] == f]
    currentfile_df = currentfile_df.reset_index(drop = True) # reset row numbers
    
    # and the numbers of each FASTA sequence type
    fastafreq_df = currentfile_df.groupby([fasta_col]).size().reset_index(name='Frequency')

    total_seq = ''
    
    # and go through each FASTA name
    for g in currentfile_df[fasta_col].unique():
        
        # get all FASTA sequences with the same name to go in the same file
        currentfasta_df = currentfile_df[currentfile_df[fasta_col] == g]
        currentfasta_df = currentfasta_df.reset_index(drop = True) # reset row numbers
        
        for h in range(0, len(currentfasta_df)):
            
            # if there is one unique name, just retrieve with the name given
            if len(currentfasta_df) == 1:
                current_fasta = currentfasta_df.loc[h, fasta_col]  
            # otherwise, get fasta name with added Roman numeral
            elif len(currentfasta_df) > 1:
                current_fasta = currentfasta_df.loc[h, fasta_col] + ' ' + convertToRoman(h+1)
        
            expected_length = currentfasta_df.loc[h, end_col] - currentfasta_df.loc[h, start_col] + 1
            entrez_seq = Entrez.efetch(db='nucleotide', id=currentfasta_df.loc[h, id_col], rettype='fasta', retmode='text', strand=currentfasta_df.loc[h, strand_col], seq_start=currentfasta_df.loc[h, start_col], seq_stop=currentfasta_df.loc[h, end_col])
            entrez_store = entrez_seq.read()
            entrez_seq.close()
            current_seq = tempSeqStorage(entrez_store, current_fasta, exp_length = expected_length)
    
            # add to total set of sequences
            if current_seq != None or current_seq == '>':
                total_seq = total_seq + current_seq
            else: print('No valid sequence could be found for sequence ' + currentfasta_df.loc[h, fasta_col] + ' in file ' + g + '.')

        
    # then, if there are sequences to save, save them into the correct file                
    if len(total_seq) > 0:
        
        # create full file name from basename
        current_filename = f + ' ' + file_dates + '.txt'

        # and write new sequence to file
        current_filepath = os.path.join(file_dir, current_filename)
        current_record = open(current_filepath, 'w')
        current_record.write(total_seq)
        current_record.close()
    else: print('No valid sequence could be found for the sequences in ' + f + '.')

# finally, if there is a temporary document made, remove it
if os.path.exists('temp_doc.txt'): 
    os.remove('temp_doc.txt')