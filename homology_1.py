# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

NOTE: This program requires command-line BLAST to be installed!

Takes as input:
    - CSV file containing a list of all FASTA sequences to make up the set of query sequences, with columns including:
        - the filepaths of the file to get each FASTA sequence from
        - the name of each FASTA sequence
        - the name to give each query sequence in the output file
        - whether to include the whole or only part of each FASTA sequence
            NOTE: values should be TRUE (include whole FASTA sequence) or FALSE (include only part of sequence)
        - the base pair along the FASTA sequence to start at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
        - the base pair along the FASTA sequence to end at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
    - the option to either create a new BLAST database from a list of sequences or find an existing BLAST database
    - BLAST database OR CSV file containing a list of all FASTA sequences to make up the set of database sequences, with columns including:
        - the filepaths of the file to get each FASTA sequence from
        - the name of each FASTA sequence
        - the name to give each database sequence in the output file
        - whether to include the whole or only part of each FASTA sequence
            NOTE: values should be TRUE (include whole FASTA sequence) or FALSE (include only part of sequence)
        - the base pair along the FASTA sequence to start at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
        - the base pair along the FASTA sequence to end at (inclusive)
            NOTE: the column must always be provided, but values are not needed for sequences where the whole sequence is
                included
        NOTE: if the file given is the same as that for the query file (regardless of the columns used), the database will
            be assumed to be the same as the set of query sequences
        - the significance level (e-value) for hits in the BLAST report
            NOTE: hits in the BLAST report with higher e-values will be ignored
        - BLAST command-line program
            NOTE: filepath MUST be Unix-readable, as it will be passed to the terminal
        - a folder to put the temporary files
            This file will be deleted when the program ends.
            NOTE: the folder name must be given, separately, in BOTH Unix-readable and Python-readable format. The folder
                given must be the same in both cases. Spaces should be avoided. Example of Unix-readable filepath is 
                'C:/Users/Example/Desktop'
        - location of the output file
To change inputs, see USER INPUTS section.

Then:
    - finds the correct FASTA sequences for the set of query sequences, and crops as requested
    - finds the BLAST database; OR finds the correct FASTA sequences for the set of database sequences, crops as requested
        and produces a new BLAST database from the sequences
    - accesses command-line BLAST to BLAST every query sequence against the set of database sequences
    - filters all hits by the provided significance level and creates tables of significant hits, including:
        - the number of significant hits for each query-database combination
        - the lowest e-value for each query-database combination
        NOTE: in the two 'CREATE TABLE' sections, there is the option to create a heatmap from the significant hits. This
            has been commented out as it is not practical for large datasets. To include, uncomment the three lines
            below '# and make heatmap' in both sections
            
Outputs:
    - an XML file containing the output of the BLAST search(es)
    - an XLSX file containing tables of significant hits including:
        - a table of the number of significant hits for each query-database combination
        - a table of the lowest e-value for each query-database combination        
        NOTE: queries are columns and database entries are rows
        
"""

import pandas as pd
import numpy as np

from Bio import SeqIO
from Bio.Blast import NCBIXML

import os
import subprocess
import time
import shutil
import glob

#import matplotlib.pyplot as pyplot
#import seaborn as sns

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
                current_start = seq_df.loc[s, start_col] - 1
                current_end = seq_df.loc[s, end_col]
    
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
# function which takes the created dataframe with all hits
# and puts it into the appropriate shape for making a heatmap
# aggregating multiple values as direction & making sure all combinations of query & sequence are represented

# takes: dataframe containing all hits - the first two columns should be the query & subject columns, and the third the values
# value to fill 'no hit' combinations with (at beginning for syntax reasons)
# list of the records of all query sequences
# list of the records of all database sequences
# name of the column of query sequence names in the data frame
# name of the column of subject sequence names in the data frame
# name of the column of values in the data frame
# option for aggregation, e.g. 'min', 'count'

# returns: a dataframe correctly 

def arrangeHeatmapData(original_df=pd.DataFrame, all_queries=list, all_db=list, qname=str, dname=str, vname=str, agg=str, fill=np.nan):
    
    # check that all original queries are in the dataframe at least once
    new_df = original_df.copy()

    for q in range(0, len(all_queries)):
        query_found = False
        
        for h in range(0, len(new_df)):
            if all_queries[q].id == new_df.loc[h, qname]: 
                query_found = True
                break
    
        # and if not, add a dummy row to the dataframe
        if query_found == False:
            new_df.loc[len(new_df.index)] = [all_queries[q].id, new_df.loc[0, dname], np.nan]
            
    # do the same for the database sequences
    for d in range(0, len(all_db)):
        db_found = False
        
        for h in range(0, len(new_df)):
            if all_db[d].id == new_df.loc[h, dname]: 
                db_found = True
                break
    
        # and if not, add a dummy row to the dataframe
        if db_found == False:
            new_df.loc[len(new_df.index)] = [new_df.loc[0, qname], all_db[d].id, np.nan]
    
    newdf_pivot = new_df.pivot_table(index=qname, columns=dname, values=vname, aggfunc=agg, fill_value =fill, dropna=False)
    return newdf_pivot

#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS

    
# filepath (without filename) for CSV file containing information on query sequences
query_filepath = r''
# filename of CSV file containing information on query sequences
query_filename = ''
# name of column containing the filepaths of the files containing the query sequences
file_qcol = ''
# name of column containing the (FASTA) names of the query sequences
fasta_qcol = ''
# name of column containing the names to give each query sequence in the output file
insert_qcol = ''
# name of column containing information on whether to include the full FASTA sequence as the query
# TRUE = include the whole FASTA sequence; FALSE = include only the partial sequence
whole_qcol = ''
# name of column containing the point in the FASTA sequence (in bp) to start the query sequence at (inclusive)
# only required for query sequences where the whole sequence is not included
start_qcol = ''
# name of column containing the point in the FASTA sequence (in bp) to end the query sequence at (inclusive)
# only required for query sequences where the whole sequence is not included
end_qcol = ''

# create a new BLAST database? 
# 'create' = create a local database from a set of sequences; 'find' = find an already existing database
database = ''

# filepath (without filename) for BLAST database OR CSV file containing information on database sequences
database_filepath = r''
# filename for BLAST database OR CSV file containing information on database sequences
database_filename = ''
# column names are ONLY required if creating a new database (database == 'create')
# name of column containing the filepaths of the files containing the database sequences (optional)
file_dcol = ''
# name of column containing the (FASTA) names of the database sequences
fasta_dcol = ''
# name of column containing the names to give each database sequence in the output file
insert_dcol = ''
# name of column containing information on whether to include the full FASTA sequence in the database
# TRUE = include the whole FASTA sequence; FALSE = include only the partial sequence
whole_dcol = ''
# name of column containing the point in the FASTA sequence (in bp) to start the database sequence at (inclusive)
# only required for database sequences where the whole sequence is not included
start_dcol = ''
# name of column containing the point in the FASTA sequence (in bp) to end the database sequence at (inclusive)
# only required for database sequences where the whole sequence is not included
end_dcol = ''

# significance level for BLAST results (higher e-values will be ignored)
sig_expect = 1e-10

# filepath (with filename) of command-line BLAST program
# MUST be Unix-readable
blast_loc = '' 

# filepaths of folder to put temporary files - will be deleted after program has run
work_folder_term = '' # a version readable by Unix
work_folder_py = r'' # a version readable by Python

# filepath of folder to put output file
results_folder = r''

#==============================================================================
# GET DATABASE & QUERY SEQUENCES

query_file = os.path.join(query_filepath, query_filename)
database_file = os.path.join(database_filepath, database_filename)

# check if query & database sequence lists are the same
if query_file == database_file: equal_dfs = True
else: equal_dfs = False

# set temporary names for query & database files
tempq_name = 'query_temp'
tempdb_name = 'database_temp'

# collate (cropped) query sequences into a single file
# and get the list of sequences
query_sequences = collateSequences(query_file, work_folder_py, tempq_name, 
                                   file_qcol, fasta_qcol, insert_qcol, whole_qcol, start_qcol, end_qcol)

# if the database sequences need creating
if database == 'create':

    # if the database and query sequences are the same
    # point the file name at it & copy the sequences
    if equal_dfs == True:
        tempdb_name = tempq_name
        database_sequences = query_sequences
        # otherwise also collate (cropped) database sequences into a single file & get the list of sequences
    else: database_sequences = collateSequences(database_file, work_folder_py, tempdb_name,
                                                file_dcol, fasta_dcol, insert_dcol, whole_dcol, start_dcol, end_dcol)

#==============================================================================
# BLAST EACH QUERY SEQUENCE AGAINST DATABASE SEQUENCES
# this is a local BLAST search so the database can be customised

# set temporary name for BLAST database (not always needed) & results file
tempBdb_name = 'database_testing'
tempr_name= 'results'

# make the BLAST database, or find the database file
if database == 'create':

    db_filepath = os.path.join(work_folder_term, tempBdb_name)
    makedb_command = blast_loc + ' -in ' + work_folder_term + '/' + tempdb_name + '.fasta -dbtype nucl -out ' + db_filepath
    makedb_process = subprocess.Popen(makedb_command,
                                      shell=True,
                                      stdin=subprocess.PIPE,
                                      stdout=subprocess.PIPE,
                                      stderr=subprocess.PIPE)

elif database == 'found': db_filepath = database_file

else: 
    print('Error! Please give instructions to either "create" or "find" the BLAST database!')

time.sleep(3)

# BLAST each query sequence against the database
# to produce a TXT & XML file
blastn_command = blast_loc + ' ' + db_filepath + ' -query ' + work_folder_term + '/' + tempq_name + '.fasta -out ' + work_folder_term + '/' + tempr_name + '.xml -outfmt 5'
blastn_process = subprocess.Popen(blastn_command,
                                  shell=True,
                                  stdin=subprocess.PIPE,
                                  stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE)

time.sleep(3)

#==============================================================================
# CLEAR UP

#ask for input for name of results files
# and move results file to permanent folder
results_name = ''
while results_name.strip().split('.')[-1] != 'xml':
    print('What would you like to call your BLAST output (must be an XML file)?')
    results_name = input()

results_filepath = os.path.join(results_folder, results_name)
shutil.move(os.path.join(work_folder_py, (tempr_name + '.xml')), results_filepath)

# delete remaining files from work folder
querytemp_file = os.path.join(work_folder_py, 'query_temp.fasta')
dbtemp_file = os.path.join(work_folder_py, 'database_temp.fasta')

if os.path.exists(querytemp_file): 
    os.remove(querytemp_file)

if os.path.exists(dbtemp_file): 
    os.remove(dbtemp_file)

for g in glob.glob(os.path.join(work_folder_py, (tempBdb_name + '*'))):
    os.remove(g)

#==============================================================================
# READ IN BLAST REPORT
# if hit is significant
# add query, hit sequence & e-value to lists
queries = []
subjects = []
evalues = []

results_handle = open(results_filepath, 'r')
blast_records = NCBIXML.parse(results_handle)

for blast_record in blast_records:
    for alignment in blast_record.alignments:        
        for hsp in alignment.hsps:
            
            if hsp.expect <= sig_expect: # if e-value is significant, add
                queries.append(blast_record.query) # name of query
                subjects.append(alignment.hit_def) # name of hit in database
                evalues.append(hsp.expect) # e-value
            
# make dataframe containing hits
hits_dict = {'Query':queries, 'Subject':subjects, 'Evalue':evalues}
hits_df = pd.DataFrame(hits_dict)

# close file
results_handle.close()

#==============================================================================
#==============================================================================
# CREATE TABLE WHICH SHOWS MOST SIGNIFICANT HITS FOR EACH INTERACTION

# create dataframe with queries as rows and database sequences as columns
# where there are multiple e-values, the lowest one will be kept
# for combinations with no values, 'n/a' will be added instead
# COMMENTED OUT HEATMAPS AS FOR LARGE SETS IT TAKES TOO LONG TO LOAD AND IS NOT READABLE

topvalues_df = arrangeHeatmapData(hits_df, query_sequences, database_sequences, 'Query', 'Subject', 'Evalue', 'min')

# and make heatmap
#sns.set_theme(style='dark')
#pyplot.figure(figsize=(8, 8))
#sns.heatmap(topvalues_df, annot=True, cmap='Blues')

#==============================================================================
# CREATE TABLE WHICH SHOWS NUMBER OF HITS ABOVE A GIVEN E-VALUE

numvalues_df = arrangeHeatmapData(hits_df, query_sequences, database_sequences, 'Query', 'Subject', 'Evalue', 'count', 0)

# and make heatmap
#sns.set_theme(style='dark')
#pyplot.figure(figsize=(8, 8))
#sns.heatmap(numvalues_df, annot=True, cmap='Reds')

#==============================================================================
# SAVE TABLES IN EXCEL WORKSHEET

#ask for input for name of worksheet containing tables
tables_name = ''
while tables_name.strip().split('.')[-1] != 'xlsx':
    print('What would you like to call the table results (must be an XLSX file)?')
    tables_name = input()
tables_filepath = os.path.join(results_folder, tables_name)

# save tables to worksheet

with pd.ExcelWriter(tables_filepath) as writer:
    topvalues_df.to_excel(writer, sheet_name="Most Significant Hits", index=True)
    numvalues_df.to_excel(writer, sheet_name="Number of Hits", index=True)





