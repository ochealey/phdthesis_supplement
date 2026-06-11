# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a list of the names of all species
    - a folder containing all BLAST reports. 
        The BLAST reports can be optionally further defined by requiring a prefix, suffix or text within the name.
        All files that fulfil these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
    - CSV file containing a list of names, e.g. species names, to change or remove (e.g. if the name in the BLAST report does
        not match up to the list of species)
    - names of gene and upstream & downstream exon for the names of sequences
        The sequence names will be of the form '>species name gene_name upstream_exon to downstream_exon'
    - queries to search for in the BLAST reports for the upstream and downstream exons
        Multiple queries can be given for each exon.
    - the significance level (e-value) for hits in the BLAST report
        NOTE: hits in the BLAST report with higher e-values will be ignored
    - global variables (email, tool & api key) for Entrez - see Entrez for further information on this.
    - a folder to put the output files
    - optionally, a prefix to add to all file names, in addition to species name & date
        NOTE: gene name or exon names will not be automatically added here. Filenames will be of the form 'prefix species name date.txt'
To change inputs, see USER INPUTS section.


Then:
    - finds all files that match the user-provided inputs
    - checks that the BLAST report is for a species in the provided list
    - within each file, searches for the upstream & downstream exon using the queries provided
    - classifies each exon as missing, non-significant, present or multiple and gets the significant hits
    - checks if the hits for the upstream & downstream exon are on the same strand, in the correct orientation; if so, retrieves the
        sequence between the upstream & downstream exon (inclusive) from Entrez
        NOTE: warns if there are multiple significant hits. Does handle multiple hits on a given strand if: a) the upstream & downstream
            hits alternate; b) the exons are not overlapping. This may be conservative compared to a manual assessment.
    - saves the sequence(s) for each report in individual FASTA files

Outputs:
    - individual FASTA files (.txt) containing the sequences found for each report

"""

################################################################
### IMPORTS

import pandas as pd
import os
import numpy as np
import re

from Bio import Entrez
from datetime import date

#==============================================================================
# GETTING INFORMATION FROM A SINGLE HIT
# given the first line of a hit, find the e_value, % identity, start, end & strand
# for that single hit and return them
# also finds the start of the next hit, and whether it is a new or the same sequence
def examineSingleHit(startline):
    e_value = 'e1'
    per_identity = 'e2' 
    start = 'e3' 
    end = 'e4' 
    strand = 'e5' 
    new_startline = 'e6'
    start_type = 'e7'
    
    # get start and end values for BLAST format a
    # start line will be 'Range' line
    if BLAST_format == 'a' and full_lines[startline].startswith('Range'):
        
        rangeline_words = full_lines[startline].strip().split()
        start = int(rangeline_words[2])
        end = int(rangeline_words[4])
            
        # if this was successful, go down to the 'Score' line
        # and get e_value, % identity and strand
        if full_lines[startline + 2].startswith('Score:'):
            scoreline = startline + 2
            
            # get e_value and turn into float
            e_value = full_lines[scoreline].strip().split()[-1]
            etemp1 = e_value.replace('Expect:', '')
            etemp2 = etemp1.replace(',', '')
            e_value = float(etemp2)
            
            identline_words= full_lines[scoreline+1].strip().split()
            # get fraction and calculate % identity to 2dp
            identity_frac = identline_words[0]
            identity_frac = identity_frac.replace('Identities:', '')
            per_frac = identity_frac.split('(')[0]
            num, den = per_frac.split('/')
            per_identity = round(float(num)/float(den)*100, 2)
            
            # get strand
            if identline_words[-2] == 'Strand:':
                strand = identline_words[-1]
                
    #for BLAST formats b and c, the score line should be the start line 
    elif (BLAST_format == 'b' or  BLAST_format == 'c') and full_lines[startline].startswith(' Score = '):
        
        scoreline = startline

        # get e_value and turn into float
        e_value = float(full_lines[scoreline].strip().split()[-1])
        
        # get fraction and calculate % identity to 2dp
        if full_lines[startline+1].startswith(' Identities = '):
            identity_frac = full_lines[startline+1].strip().split()[2]
            num, den = identity_frac.split('/')
            per_identity = round(float(num)/float(den)*100, 2)
    
        # get strand
        if full_lines[startline+2].startswith(' Strand='):
            strand1 = full_lines[startline+2].strip().split()[0]
            strand = strand1.replace('Strand=', '')
        
        # get the starting value - this will be the end value if the strand is 'Plus/Minus'
        if strand == 'Plus/Plus': start = int(full_lines[scoreline+6].strip().split()[1])
        elif strand == 'Plus/Minus': end = int(full_lines[scoreline+6].strip().split()[1])
        
    # then, for all formats, find the end of the hit
    # ie the point where the alignment of the two sequences ends
    for c in range(scoreline+1, len(full_lines)):
        checking_line = full_lines[c]

        # first, find the start of the next alignment
        # then go up the appropriate number of lines to the last line of this alignment
        if checking_line.startswith('Range '): 
            end_line = c-5
            new_startline = c
            start_type = 'same sequence'
            break
        elif checking_line.startswith('>'): 
            if BLAST_format == 'a': end_line = c-4
            elif BLAST_format == 'b' or BLAST_format == 'c': end_line = c-3
            new_startline = c
            start_type = 'new sequence'
            break
        elif checking_line.startswith('Query #'): 
            end_line = c-6
            new_startline = c
            start_type = 'end of query'
            break
        elif checking_line.startswith(' Score = '): 
            end_line = c-3
            new_startline = c
            start_type = 'same sequence'
            break
        elif checking_line.startswith('Query= ') or checking_line.startswith('  Database'): 
            end_line = c-3
            new_startline = c
            start_type = 'end of query'
            break
        elif checking_line.startswith('Lambda  '): 
            end_line = c-4
            new_startline = c
            start_type = 'end of query'
            break
        elif c == len(full_lines)-1 and BLAST_format == 'a':
            new_startline = c
            start_type = 'end of query'
        
    # then get the end value for b and c
    # or the start value if the strand is 'Plus/Minus'
    if BLAST_format == 'b' or BLAST_format == 'c':
        if strand == 'Plus/Plus': end = int(full_lines[end_line].strip().split()[-1])
        elif strand == 'Plus/Minus': start = int(full_lines[end_line].strip().split()[-1])
            
    return [e_value, per_identity, start, end, strand, new_startline, start_type]

#==============================================================================
# GETTING INFORMATION FROM BLAST REPORT
# takes one list per exon to be checked sequentially as argument (ie if the first
# exon is not found, then the second exon is checked)
# each list should contain, from beginning to end: query line for format A, 
# query line for format B, error for no start value, error for no end value,
# error for multiple alignments, error for no significant alignments

def examine_report(search_list, starting_line):    
    
    #reset variables
    exon_found = False
    sequenceID = []
    strand = []
    start = []
    end = []
    e_value = []
    per_identity = []
    error = []
    save_line = starting_line
    
    # read through each line, searching for the second query
    for l in range(starting_line, len(full_lines)):
        current_line = full_lines[l]

        #check that the query is present, depending on the expected line
        for search_term in search_list:
            if current_line.startswith(search_term):

                    save_line = l
                    
                    #decide how many lines to go down based on format
                    if BLAST_format == 'a': lines1 = 2
                    elif BLAST_format == 'b': lines1 = 6
                    elif BLAST_format == 'c': lines1 = 4
                    else: lines1 = 'error!'
                   
                    # check that there are significant alignments
                    if full_lines[l+lines1].startswith('Sequences producing significant alignments:'):
                        # note that the exon was present
                        exon_found = True
                        
                        # go down to just below the first alignment (different line number depending on format)
                        if BLAST_format == 'a': lines2 = lines1 + 2
                        elif BLAST_format == 'b' or BLAST_format == 'c': lines2 = lines1 + 1
                        
                        # go through each alignment individually
                        # first finding the sequence ID, 
                        # and then finding the values for all the hits for that alignment
                        
                        # set first startline as being the first '>' down from the current line
                        # the correct line will be found in the while loop
                        for x in range(l + lines1, len(full_lines)-1):
                            checking_line2 = full_lines[x]
                            if checking_line2.startswith('>'):
                                startline = x
                                break
                        
                        start_type = 'new sequence' # and start type as being a new sequence
                        skip = False
                        # on the first run through in BLAST formats b and c, the line will be blank
                        # so the program has to ignore this only on the first run through
                        blind_eye = True 
                        
                        # keep going down the list of alignments until there are none left
                        while (full_lines[l+lines2] != '\n' or blind_eye == True) and (not start_type == 'end of query'):
                            
                            hit_info = ['error1', 'error2', 'error3', 'error4', 'error5', 'error6', 'error7']
                            blind_eye = False    
                            
                            # if this is the same sequences as last time
                            # keep the sequence ID the same
                            # and just get info for the new hit
                            if start_type == 'same sequence':
                                hit_info = examineSingleHit(startline)
                                
                            # otherwise, if this is a different sequence
                            # find the new sequence ID
                            elif start_type == 'new sequence':
        
                                lines2 = lines2 + 1 # go one line down the list of alignments to get the sequence ID for b and c
                                if BLAST_format == 'b' or BLAST_format == 'c':
                                    current_seq_ID = full_lines[l+lines2].strip().split()[0]
                                    
                                # find the new start line
                                # (may be a slightly different number of lines down each time)
                                for y in range(startline+1, len(full_lines) - 1): #start from one below the sequence name '>...'
                                    
                                    checking_line0 = full_lines[y]
                                    if checking_line0.startswith('Range ') or checking_line0.startswith(' Score = '):
                                        startline = y
                                        
                                        # get sequence ID for BLAST_format a
                                        if BLAST_format == 'a': current_seq_ID = full_lines[y-1].strip().split()[2]
                                        break
                                    elif checking_line0.startswith('>') or checking_line0.startswith('Query #') or checking_line0.startswith('Query= ') or checking_line0.startswith('  Database') or checking_line0.startswith('Lambda  '):
                                        skip = True    # something has gone wrong if one of these turns up first!
                                        start_type = 'end of query'
                                        break 
        
                                # then get info for the new hit, as long as a valid line was found
                                if skip == False:
                                    hit_info = examineSingleHit(startline)
                            
                            #print(searchA, hit_info) # for testing
                            # then append the sequence info and hit into the various outputs
                            sequenceID.append(current_seq_ID)
                            e_value.append(hit_info[0])
                            per_identity.append(hit_info[1])
                            start.append(hit_info[2])
                            end.append(hit_info[3])
                            strand.append(hit_info[4])
                            startline = hit_info[5]
                            start_type = hit_info[6]
                            save_line = hit_info[5]
                            
                            # give exon status as found unless an error occurred
                            if hit_info[4] == 'error5' or hit_info[4] == 'e5': error.append('error')
                            else: error.append('found')
                            
                            if skip == True: break # if a valid line was not found, get out of the loop! something is wrong
                            
                    # for BLAST format A, if there are no alignments
                    elif BLAST_format == 'a' and full_lines[l+lines1] == 'No significant similarity found.\n':
                        error.append('missing')
                    
    # for BLAST formats B & C, if there are no alignments
    if (BLAST_format == 'b' or BLAST_format == 'c') and exon_found == False:
        error.append('missing')
                
    return np.array([sequenceID, e_value, per_identity, start, end, strand, error, save_line], dtype = object)

#==============================================================================
# COMPARING A LIST OF HITS FOR ONE QUERY SEQUENCE TO CHECK IF AN EXON IS PRESENT
# with the hierarchy multiple > present > not significant > missing
def summariseQueryResult(hit_list, sig_e):
    
    sig_count = 0
    ns_exon = False
    miss_exon = False
    status = 'sumerror'

    # look at the error messages for each hit, and determine how many are significant
    # the only valid way of determining list length is using errors, as missing exons have empty lists
    for h in range(0, len(hit_list[6])):
        
        # if the hit was 'found'
        if hit_list[6][h] == 'found':
            
            if hit_list[1][h] <= sig_e: # check its e-value for significance
                sig_count = sig_count + 1 # if the hit is significant, count it as such    
                if sig_count >= 2: break # stop counting if two significant results have been found
                
            else: ns_exon = True # otherwise, note if a non-significant exon is present
        
        elif hit_list[6][h] == 'missing': miss_exon = True # note if a missing exon is present
        elif hit_list[6][h] == 'error': return status # if an error has occurred, the summary is invalid
        
    # then determine from the counters which status is overall correct
    # with the hierarchy multiple > present > not significant > missing
    if sig_count >= 2: status = 'multiple' # if multiple significant results were found
    elif sig_count == 1: status = 'present' # if only one significant result was found
    elif sig_count == 0: # if there were no significant results
        if ns_exon == True: status = 'non-sig' # if there was a non-significant result
        elif miss_exon == True: status = 'missing' # if there were no non-significant results, but there was a missing result
    
    return status

#==============================================================================
# TAKES A LIST OF HITS AND RETURNS ANOTHER LIST WITH ONLY SIGNIFICANT HITS
# requires a list of hits as produced by examine_report(), and a significance level

def significantValuesOnly(hit_list, sig_level):
    
    seqIDs = []
    e_values = []
    per_identity = []
    start = []
    end = []
    strand = []
    error = []
    
    # if there are no hits at all, returns None
    if hit_list[6] == ['missing']: return None
    
    # go through every hit in the hit_list
    # and delete those that are not significant
    for i in range(0, len(hit_list[6])):
        
        # if the hit shows an error, the summary is invalid, so return 'error'
        if hit_list[6][i] == 'error': return 'error'
        
        # if a hit was found, check whether it is significant or not
        elif hit_list[6][i] == 'found':
            
            # if it is significant, add the hit information to the various lists
            if hit_list[1][i] <= sig_level:
                seqIDs.append(hit_list[0][i])
                e_values.append(hit_list[1][i])
                per_identity.append(hit_list[2][i])
                start.append(hit_list[3][i])
                end.append(hit_list[4][i])
                strand.append(hit_list[5][i])
                error.append(hit_list[6][i])
    
    return np.array([seqIDs, e_values, per_identity, start, end, strand, error, hit_list[7]], dtype = object)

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
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath of folder containing BLAST reports
file_loc = r''
# preamble to search for at the beginning of all file names (optional)
dir_preamble = ''
# suffix to search for at the beginning of all file names (optional)
dir_suffix = ''
# string to search for in all file names (optional)
dir_string = ''

# filepath (without filename) of file containing species names
species_filepath = r''
# filename of file containing species names
species_filename = ''
# name of sheet in file containing species names
species_sheet = ''
species_col = '' # name of column containing species names

# CSV files of species with names to change
# set file name as 'n/a' to ignore
# filepath of file of species with names to change
changes_filepath = r''
# filename of file of species with names to change
changes_filename = ''
report_col = '' # name of column with original names (in BLAST report!)
newname_col = '' # name of column with name to change to (should be in species file)

#------------------------------------------------------------------------------
# name of gene - for FASTA files sequence names only
gene_name = ''
# names of upstream & downstream exon - for FASTA file sequence names only
upexon_name = ''
downexon_name = ''

# list of query/queries to search for for upstream exon
upexon_query = ['', '']
# list of query/queries to search for for downstream exon
downexon_query = ['', '']

# significance level for BLAST results (higher e-values will be ignored)
significant_e = 1e-10

# global variables for Entrez
Entrez.email = ''
Entrez.tool = ''
Entrez.api_key = ''

#------------------------------------------------------------------------------
# filepath of directory to add files to
file_dir = r''
# prefix to add to file names (optional); species name & date will also be added
output_basename = ''

#==============================================================================
# set working directory to 'Data Repository'
os.chdir(file_dir)

# get the list of species from the species names file & changes file
species_file = os.path.join(species_filepath, species_filename)
species_df = pd.read_excel(species_file, species_sheet, usecols = [species_col])
sp_names_man = species_df[species_col]

if changes_filename != 'n/a':
    changes_file = os.path.join(changes_filepath, changes_filename)
    changes_df = pd.read_csv(changes_file)

# get todays data in the format YYMMDD
file_dates = date.today().strftime('%y%m%d')
#==============================================================================
### GET INFORMATION FROM BLAST REPORT
# get the following:
    # for each exon, the seq ID, strand ID, e_value, % identity & quality control
    # for exons C, 1 and 10, also the start and end sequence values and the start and end sequences
    # but it's easier to do this for all of them too
# get this for every species in the species list

# for every species, find the BLAST report in the given folder
dr_files = [file_path for _, _, file_path in os.walk(file_loc)] # get the names of all files
dr_filenames = dr_files[0] #to get a list instead of a list of lists

for s in range(0, len(sp_names_man)):
    
    # look for the species in the names of the data repository files
    for dr in dr_filenames:
        
        # reset variables
        seq_length = None
        
        # if the species name is found in the file
        # and it has the format 'dir_preamble ***** dir_string ***** dir_suffix'      
        if (sp_names_man[s] in dr) and (dir_string in dr) and (dr.startswith(dir_preamble)) and (dr.endswith(dir_suffix)):
            current_BLAST_report = open(os.path.join(file_loc, dr))
            full_lines = current_BLAST_report.readlines()
            current_BLAST_report.close()
      
            #-----------------------------------------------------------
            # get the information from that species's BLAST report        
    
            # first, DETERMINE THE BLAST FORMAT
            # skip if the report is blank, or not in the correct format
            if len(full_lines) == 0: continue
        
            # the three expected formats
            
            # until I can restore the damaged files, leave a try-except here
            try:
                if full_lines[0].startswith('RID:'):
                    BLAST_format = 'a'
                elif full_lines[0] == 'BLASTN 2.11.0+\n' and full_lines[3].strip().split()[1] == 'Stephen':
                    BLAST_format = 'c'
                elif full_lines[0] == 'BLASTN 2.11.0+\n' and full_lines[1].strip().split()[1] == 'Zheng':
                    BLAST_format = 'b'
            
                # otherwise, if there is some other format
                else: continue
            except: continue    

            # then CHECK THE SPECIES NAME - if the species name does not match up, then skip that species
            # there may be an error if the full-length CYP2J19 is not present - 
            # in this case, assume the species name is okay, but put an error in the errors column
            report_name = 'n/a'
            false_name = 'n/a'

            # get the species name that should be present in the BLAST report
            if changes_filename != 'n/a':
                change_name = False
                for c in range(0, len(changes_df)):
                   if sp_names_man[s] == changes_df.loc[c, newname_col]: 
                       report_name = changes_df.loc[c, report_col]
                       change_name = True
                if change_name == False: report_name = sp_names_man[s]

# what to do if change_name == True??

            try:
                if BLAST_format == 'a' and ' '.join([full_lines[9].strip().split()[0], full_lines[9].strip().split()[1]]) != report_name: 
                    continue
                    print('The species name ' + sp_names_man[s] + ' could not be verified.')
                elif BLAST_format == 'b' and ' '.join([full_lines[19].strip().split()[1], full_lines[19].strip().split()[2]]) != report_name: 
                    continue 
                    print('The species name ' + sp_names_man[s] + ' could not be verified.')
                elif BLAST_format == 'c' and ' '.join([full_lines[23].strip().split()[1], full_lines[23].strip().split()[2]]) != report_name: 
                    continue
                    print('The species name ' + sp_names_man[s] + ' could not be verified.')
            except: print('The species name ' + sp_names_man[s] + ' could not be verified.')
            
            
            #==================================================================
            # now GET THE INFORMATION 
            # by going through and searching for each exon individually
            # and saving the list in the appropriate column (by column number, using column name does not allow a list to be passed to a cell)
            downexon_data = examine_report(downexon_query, 0)
            upexon_data = examine_report(upexon_query, 0)
            
            # determine the exon status (missing, not significant, present, multiple)
            downexon_status = summariseQueryResult(downexon_data, significant_e)
            upexon_status = summariseQueryResult(upexon_data, significant_e)
            
            # get the significant hits 
            downe_sighits = significantValuesOnly(downexon_data, significant_e)
            upe_sighits = significantValuesOnly(upexon_data, significant_e)

#==============================================================================
# GET CYP2J19 SEQUENCE FROM ENSEMBL DATABASE BASED ON DATA FROM BLAST REPORT
# first, check that there is a valid result to get a sequence for
# and then save the sequence from the Ensembl database to file
            
            current_intron_seq = None
            seq_counter = 1
            new_seq = ''

            # and one to test strand numbers for multiple sequences
            seqinfo_df = pd.DataFrame(columns=['Sequence ID', 'Exon', 'Strand', 'Start', 'End'])
            
            # skip over any species with a missing or non-significant exon, or that have thrown an error:
            if upexon_status == 'missing' or upexon_status == 'non-sig' or upexon_status == 'sumerror' or downexon_status == 'missing' or downexon_status == 'non-sig' or downexon_status == 'sumerror':
                print('The intron(s) for ' + sp_names_man[s] + ' could not be found due to the lack of one or both exons.')
            
            elif upexon_status == 'sumerror' or downexon_status == 'sumerror' or upexon_status == 'senerror' or downexon_status == 'senerror':
                print('The intron(s) for ' + sp_names_man[s] + ' could not be found due to an error when retrieving the exons.')
            
            #------------------------------------------------------------------
            # first, if there is only one (significant) hit for exons C and 1
            elif downexon_status == 'present' and upexon_status == 'present':
                
                # get the sequence ID, strand, start and end values for the significant exons
                # (should only be a single set of values, so throw an error if not)
                if len(upe_sighits[0]) > 1 or len(downe_sighits[0]) > 1:
                    print('Warning! Significant values for ' + sp_names_man[s] + ' may be being ignored!')
                
                upe_sequenceID = upe_sighits[0][0]
                upe_start = upe_sighits[3][0]
                upe_end = upe_sighits[4][0]
                upe_strand = upe_sighits[5][0]
    
                downe_sequenceID = downe_sighits[0][0]
                downe_start = downe_sighits[3][0]
                downe_end = downe_sighits[4][0]
                downe_strand = downe_sighits[5][0]
                
                # check their sequence IDs are the same
                if upe_sequenceID == downe_sequenceID:

                    # check their strands are the same
                    if upe_strand == downe_strand:
                    
                        # then check if exon C comes before exon 1
                        # and if it does, get the intron sequence from the NCBI Entrez database
                        if upe_strand == 'Plus/Plus' and upe_end < downe_start:
                            current_intron_seq = Entrez.efetch(db='nucleotide', id=upe_sequenceID, rettype='fasta', retmode='text', strand=1, seq_start=upe_start, seq_stop=downe_end)
                        elif upe_strand == 'Plus/Minus' and downe_end < upe_start:
                            current_intron_seq = Entrez.efetch(db='nucleotide', id=upe_sequenceID, rettype='fasta', retmode='text', strand=2, seq_start=downe_start, seq_stop=upe_end)
                        else: # throw an error if the exons are the wrong way around
                            current_intron_seq = 'oopsie'
                            print('The intron for ' + sp_names_man[s] + ' could not be found, as the exons are in the wrong configuration.')
                        
                        
                        if current_intron_seq == 'oopsie': pass # this prevents the above error being caught again
                        # if the above worked, create one continuous sequence and name it accordingly
                        elif current_intron_seq != None:
                            
                            # save it to a file
                            current_intron_filename = output_basename + ' ' + sp_names_man[s] + str(file_dates) + '.txt'
                            out_seq = open(current_intron_filename, 'w')
                            out_seq.write(current_intron_seq.read())
                            out_seq.close()
                            current_intron_seq.close()
                            
                            # then load the file and remove the first line
                            current_intron_record = open(current_intron_filename, 'r')
                            intron_lines = current_intron_record.readlines()[1:] # remove first line, ie sequence header
                            current_intron_record.close()
                            
                            # create the new first line and add it to the start of the document
                            new_designator = '>' + sp_names_man[s] + ' ' + gene_name + ' ' + upexon_name + ' to ' + downexon_name + '\n'
                            new_seq = new_designator
                            
                            # remove line breaks and create one long sequence
                            for line in intron_lines:
                                final_line = line.replace('\n', '').replace('\r', '')
                                new_seq = new_seq + final_line
                        
                            # write new sequence to file
                            current_intron_record = open(current_intron_filename, 'w')
                            current_intron_record.write(new_seq)
                            current_intron_record.close()
                        
                        else: print('The intron for ' + sp_names_man[s] + ' could not be retrieved from Entrez.')
                        
                    else: print('The intron for ' + sp_names_man[s] + ' could not be found, as the exons are on different strands.')
                else: print('The intron for ' + sp_names_man[s] + ' could not be found, as the exons are on different sequences.')
                        
            #------------------------------------------------------------------            
            # or, where there are multiple sequences
            elif upexon_status == 'multiple' or downexon_status == 'multiple':
                
                print('There are multiple significant hits for ' + sp_names_man[s] + '.') # note that this species has multiple hits
                
                # create (or reset) dataframe to test strand numbers for multiple sequences
                seqinfo_df = pd.DataFrame(columns=['Sequence ID', 'Exon', 'Strand', 'Start', 'End'])
                
                # get the information for each significant hit for both exons
                for n in [upe_sighits, downe_sighits]:
                    for o in range(0, len(n[0])):
                        # if the hit is significant, append the hit to the sequence info data frame
                        if n[1][o] <= significant_e:
                            
                            if (n == upe_sighits).all(): exon = 'upstream'
                            elif (n == downe_sighits).all(): exon = 'downstream'
                            
                            seqinfo_temp = pd.DataFrame([[n[0][o], exon, n[5][o], n[3][o], n[4][o]]],
                                                        columns = ['Sequence ID', 'Exon', 'Strand', 'Start', 'End'])
                            seqinfo_df = pd.concat([seqinfo_df, seqinfo_temp])
                
                # check if the number of significant hits on each strand match up for the two exons
                hitfreq_df = seqinfo_df.groupby(['Sequence ID', 'Exon']).size().reset_index(name='Frequency') # create a data frame with the number of values for each instance where sequence ID & exon are the same
                warning_list = []
                
                for p in range(0, len(hitfreq_df)): # for each row
                    for q in range(0, len(hitfreq_df)): # check against all other rows
                    
                        if hitfreq_df.iat[q, 0] == hitfreq_df.iat[p,0]: # if the sequence IDs are the same
                            if hitfreq_df.loc[q, 'Frequency'] == hitfreq_df.loc[p, 'Frequency']: continue # if the frequencies are the same, keep going
                            else: # otherwise
                                if hitfreq_df.iat[q, 0] not in warning_list: # unless this problem has been caught already
                                    warning_list.append(hitfreq_df.iat[q, 0]) # mark as a row to remove
                                    continue # and continue
                        
                        if q == len(hitfreq_df): # if the loop goes through all entries without finding the correct one 
                            if hitfreq_df.iat[q, 0] not in warning_list: # unless this problem has been caught already
                                warning_list.append(hitfreq_df.iat[q, 0]) # also mark a warning
                
                matchedhit_df = seqinfo_df
                
                for r in warning_list: # remove invalid rows from data frame
                    matchedhit_df = matchedhit_df[matchedhit_df['Sequence ID'] != r]
                
                # then for each strand where the significant hits *do* match up (ie all those in the new data frame)
                # first, put the list of start values for both exons (together) in order along the strand
                matchedhit_df = matchedhit_df.sort_values(['Sequence ID', 'Start'], axis = 0, ignore_index = True)
                
                for u in hitfreq_df['Sequence ID'].unique(): # for each different sequence ID
                    
                    # second, check that the hits for the front and back exons alternate    
                    # and if they do, check that there is a gap between the two exons each time
                    cut_matchedhit = matchedhit_df[matchedhit_df['Sequence ID'] == u] # get the hits for just that strand
                    cut_matchedhit = cut_matchedhit.reset_index(drop = True) # reset row numbers
                        
                    alternating = True
                    gap_exists = True
                        
                    for v in range(0, len(cut_matchedhit), 2):
                        if len(cut_matchedhit) < 2: 
                            alternating = False # if there is only one entry for the sequence ID, there cannot be a correct sequence
                            break
                        if cut_matchedhit.loc[v, 'Exon'] == 'downstream' and cut_matchedhit.loc[v+1, 'Exon'] == 'upstream': 
                            if cut_matchedhit.loc[v, 'Strand'] == 'Plus/Minus' and cut_matchedhit.loc[v, 'End'] >= cut_matchedhit.loc[v+1, 'Start']: # if this is the sequence to get, and the two exons overlap
                                gap_exists = False
                                break
                        elif cut_matchedhit.loc[v, 'Exon'] == 'upstream' and cut_matchedhit.loc[v+1, 'Exon'] == 'downstream': 
                            if cut_matchedhit.loc[v, 'Strand'] == 'Plus/Plus' and cut_matchedhit.loc[v, 'End'] >= cut_matchedhit.loc[v+1, 'Start']: # if this is the sequence to get, and the two exons overlap
                                gap_exists = False
                                break
                        else: 
                            alternating = False
                            print('The intron(s) on sequence ' + u + ' for ' + sp_names_man[s] + ' could not be found, as the exons are improperly arranged along the sequence.')
                            break
                    
                    if alternating and gap_exists: # if they do alternate and there are gaps between all exons as expected
                    
                        # get each valid sequence through Entrez
                        for w in range(0, len(cut_matchedhit), 2):
                            if cut_matchedhit.loc[w, 'Strand'] == 'Plus/Plus':
                                current_intron_seq = Entrez.efetch(db='nucleotide', id=cut_matchedhit.loc[w, 'Sequence ID'], rettype='fasta', retmode='text', strand=1, seq_start=cut_matchedhit.loc[w, 'Start'], seq_stop=cut_matchedhit.loc[w+1, 'End'])
                            elif cut_matchedhit.loc[w, 'Strand'] == 'Plus/Minus':
                                current_intron_seq = Entrez.efetch(db='nucleotide', id=cut_matchedhit.loc[w, 'Sequence ID'], rettype='fasta', retmode='text', strand=2, seq_start=cut_matchedhit.loc[w, 'Start'], seq_stop=cut_matchedhit.loc[w+1, 'End'])
                    
                            # if this worked    
                            if current_intron_seq != None:
                                
                                # save sequence to a temporary file
                                # so it doesn't keep loading from Entrez
                                temp_seq = open('temp_doc.txt', 'w')
                                temp_seq.write(current_intron_seq.read())
                                temp_seq.close()
                                current_intron_seq.close()
                                
                                # then load the file and remove the first line
                                current_intron_record = open('temp_doc.txt', 'r')
                                intron_lines = current_intron_record.readlines()[1:] # remove first line, ie sequence header
                                current_intron_record.close()
                                
                                # create the new first line 
                                # with a roman numeral on the end, to distinguish it from the other sequences
                                # and add to the start of the sequence
                                new_designator = '>' + sp_names_man[s] + ' ' + gene_name + ' ' + upexon_name + ' to ' + downexon_name + ' ' + convertToRoman(seq_counter) + '\n'
                                seq_counter = seq_counter + 1
                                new_seq = new_seq + new_designator
                                
                                # remove line breaks and create one long sequence
                                for line in intron_lines:
                                    final_line = line.replace('\n', '').replace('\r', '')
                                    new_seq = new_seq + final_line
                        
                                # finally, add a blank line between sequences
                                new_seq = new_seq + '\n' + '\n'
                    
                            else: print('An intron on sequence ' + u + ' for ' + sp_names_man[s] + ' could not be retrieved from Entrez.')
                    else: print('The intron(s) on sequence ' + u + ' for ' + sp_names_man[s] + ' could not be found, as the exons are improperly arranged along the sequence.')
                    
                # then, if there is a sequence to save
                if len(new_seq) > 0:
                    # get the new filename
                    current_intron_filename = output_basename + ' ' + sp_names_man[s] + str(file_dates) + '.txt'
                    
                    # and write new sequence to file
                    current_intron_record = open(current_intron_filename, 'w')
                    current_intron_record.write(new_seq)
                    current_intron_record.close()
                else: print('No valid sequence could be found for ' + sp_names_man[s] + '.')
                
# finally, if there is a temporary document made, remove it
if os.path.exists('temp_doc.txt'): 
    os.remove('temp_doc.txt')