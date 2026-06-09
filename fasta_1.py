# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - CSV file containing a list of all FASTA sequences to collate, with columns including:
        - the filepath of the file to get each FASTA sequence from
        - the name of each FASTA sequence
        - whether to include the whole or only part of each FASTA sequence
            NOTE: values should be TRUE (include whole FASTA sequence) or FALSE (include only part of sequence)
        - the base pair along the FASTA sequence to start at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
        - the base pair along the FASTA sequence to end at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
        - optionally, the new name to give each FASTA sequence  
            NOTE: set to 'ignore', to use the original names
    - location and name of a temporary file
        This file will be deleted when the program ends.
    - location and name of the output file
To change inputs, see USER INPUTS section.

Then:
    - finds the correct FASTA sequences in the given files, and crops as requested
    - changes names of FASTA sequences if requested
    - adds all FASTA sequences to a single TXT file
    
Outputs:
    - a TXT file, in FASTA format, containing all FASTA sequences

"""

from Bio import SeqIO
from datetime import datetime
import os
import pandas as pd
import re

#==============================================================================
#==============================================================================
# FUNCTIONS
#==============================================================================
# function which takes a possible filepath
# checks if it is an existing file, if not, looks for a file with that code in a given folder

def findFilepath(possible_fp):
    
    # check if this is a file that exists and if so return it
    if os.path.exists(possible_fp): return possible_fp
        
    # if the code is of incorrect format or not found, print an error message and return nothing
    print('Error! The file ' + possible_fp + ' could not be found!')    
    
#==============================================================================
# function which takes all the sequences named in a given file
# and collates them into a FASTA file suitable for use when BLASTing 

# takes: filepath of a file which lists the sequences; (temporary) folder to save file;
# name of file (without extension); names of columns in order:
    # file name - FASTA sequence name - insertion name - whole sequence? - start bp - end bp
# returns the list of sequences

def collateSequences(sequence_file, temp_folder, file_name, file_col, fasta_col, insert_col, whole_col, start_col, end_col):
    
    # read in the list of sequences
    seq_df = pd.read_csv(sequence_file)
    sequences = []
    
    # for each listed sequence
    for s in range(0, len(seq_df)):
        
        found_sequence = False
    
        # find correct sequence in FASTA file
        current_fp = seq_df.loc[s, file_col]
        
        # check if filepath or file code was given
        # and return filepath if file code was given
        current_file = findFilepath(current_fp)
        
        current_fastaseq = seq_df.loc[s, fasta_col]
        current_id = seq_df.loc[s, insert_col]
    
        for seq_record in SeqIO.parse(current_file, 'fasta'):
        
            if seq_record.description == current_fastaseq:
                found_sequence = True
                correct_seq = seq_record
    
        # if sequence was found
        if found_sequence == True:
            
            # rename id to sequence name
            correct_seq.id = current_id
            # and remove extra description
            correct_seq.description = ''
            
            # snip to the correct length if necessary
            if seq_df.loc[s, whole_col] == False:
                current_start = int(seq_df.loc[s, start_col] - 1)
                current_end = int(seq_df.loc[s, end_col])
    
                long_seq = correct_seq.seq
                short_seq = long_seq[current_start:current_end]
                correct_seq.seq = short_seq
            
            # add to list of sequences
            sequences.append(correct_seq)
            
        # or make note that sequence could not be found
        elif found_sequence == False:
            print('Error! Sequence ', current_id, 'could not be found in the file!')
    
    # save query sequences to FASTA file
    seqtemp_file = os.path.join(temp_folder, (file_name + '.fasta'))
    SeqIO.write(sequences, seqtemp_file, 'fasta')
    return sequences

#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath (without filename) for CSV file containing information on FASTA files to collate
sequence_filepath = r''
# filename for CSV file containing information on FASTA files to collate
sequence_filename = ''
# name of column containing the filepaths of the files to get the FASTA sequences from
file_col = ''
# name of column containing the names of the FASTA sequences
fasta_col = ''
# name of column containing information on whether to include the full FASTA sequence
# TRUE = include the whole FASTA sequence; FALSE = include only the partial sequence
whole_col = ''
# name of column containing the point in the FASTA sequence (in bp) to start at (inclusive)
# only required for FASTA sequences where the whole sequence is not included
start_col = ''
# name of column containing the point in the FASTA sequence (in bp) to end at (inclusive)
# only required for FASTA sequences where the whole sequence is not included
end_col = ''    
# name of column containing the new name for each FASTA sequence (optional)
# put 'n/a' to ignore and use original names
name_col = '' 

# filepath of folder to put temporary file - will be deleted after program has run
work_folder = r''
# filename of temporary file
work_file = ''

# filepath of folder to put output file
results_folder = r''
# filename of output file; date will be added to end
results_basename = ''

#==============================================================================
# GET LIST OF SEQUENCES

# get the list of sequences
if name_col == 'n/a': name_col = fasta_col

all_sequences = collateSequences(os.path.join(sequence_filepath, sequence_filename), work_folder, work_file, 
                                   file_col, fasta_col, name_col, whole_col, start_col, end_col)

#==============================================================================
# SAVE SEQUENCES

results_name = results_basename + ' ' + datetime.now().strftime('%y%m%d') + '.txt'
results_file = os.path.join(results_folder, results_name)

SeqIO.write(all_sequences, results_file, 'fasta')

if os.path.exists(os.path.join(work_folder, work_file)):
    work_name = work_file + '.fasta'
    os.remove(os.path.join(work_folder, work_name))
