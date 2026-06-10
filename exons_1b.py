# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a list of the names of all species
        NOTE: any BLAST reports for species not found in this list will be ignored
    - a folder containing all BLAST reports. 
        The BLAST reports can be optionally further defined by requiring a prefix, suffix or text within the name.
        All files that fulfil these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - finds all files that match the user-provided inputs
    - checks that the BLAST report is for a species in the provided list
        NOTE: has a built-in exception for Apteryx mantelli, as the BLAST report is for A. australis mantelli
    - within those files, searches for all exons of CYP2J19 and finds the lowest e-value for each exon
        NOTE: concatenates chicken & zebra finch exons by prioritising the one with the most e-values, then ZF if equal
        NOTE: exon 1 and exon 1A are concatenated in this file and would have to be separated for an accurate result

Outputs:
    - a CSV table of the lowest e-value for each of the exons of CYP2J19 in each species

"""

################################################################
### IMPORTS

import pandas as pd
import os
import numpy as np
from openpyxl import load_workbook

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
            strand = full_lines[startline+2].strip().split()[0]
            strand.replace('Strand=', '')
        
        # get the starting value
        start = full_lines[scoreline+6].strip().split()[1]
        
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
    if BLAST_format == 'b' or BLAST_format == 'c':
        end = int(full_lines[end_line].strip().split()[-1])
            
    return [e_value, per_identity, start, end, strand, new_startline, start_type]

#==============================================================================
# GETTING INFORMATION FROM BLAST REPORT
# takes one list per exon to be checked sequentially as argument (ie if the first
# exon is not found, then the second exon is checked)
# each list should contain, from beginning to end: query line for format A, 
# query line for format B, error for no start value, error for no end value,
# error for multiple alignments, error for no significant alignments

def examine_report(searchA, searchB, errorstart, errorend, errormultiple, errorno, starting_line):    
    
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
        if current_line.startswith(searchA) or current_line == (searchB): #or (searchA.startswith('Query #28: SRB exon C') and current_line.startswith('Query #25: SRB exon C')):
            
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

                        lines2 = lines2 + 1 # go one line down the list of alignments
                        if BLAST_format == 'a':
                            current_seq_ID = full_lines[l+lines2].strip().split()[-1]
                        elif BLAST_format == 'b' or BLAST_format == 'c':
                            current_seq_ID = full_lines[l+lines2].strip().split()[0]
                            
                        # find the new start line
                        # (may be a slightly different number of lines down each time)
                        for y in range(startline+1, len(full_lines) - 1): #start from one below the sequence name '>...'
                            
                            checking_line0 = full_lines[y]
                            if checking_line0.startswith('Range ') or checking_line0.startswith(' Score = '):
                                startline = y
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
                large_df.loc[s, 'Errors'] = errorno
                error.append('missing')
            
    # for BLAST formats B & C, if there are no alignments
    if (BLAST_format == 'b' or BLAST_format == 'c') and exon_found == False:
        large_df.loc[s, 'Errors'] = errorno
        error.append('missing')
        
    
    return np.array([sequenceID, e_value, per_identity, start, end, strand, error, save_line], dtype = object)

#==============================================================================
# COMPARING TWO QUERY SEQUENCES TO GET THE SUMMARY E-VALUES
# prioritising the longest set first, and then resultA

def checkExonSeniority(resultA, resultB):
    
    e_values = 'senerror'
    
    if resultA == 'sumerror' or resultB == 'sumerror': pass # if an error has occurred, the check is invalid
    
    # check neither of them has a missing result (and if they do, return the other)
    # note that if both are missing, this will simply return a missing result
    if resultA == 'missing': return resultB
    elif resultB == 'missing': return resultA
    
    # compare the lengths of the two results and return the longest
    if len(resultA) > len(resultB): e_values = resultA
    elif len(resultB) > len(resultA): e_values = resultB 

    # if they are the same length, prioritise result A
    elif len(resultA) == len(resultB): e_values = resultA
    
    return e_values

#################################################################
#################################################################
#################################################################
#################################################################
#################################################################

# USER INPUTS
#----------------------------------------------------------------
# filepath for XLSX file containing species names
characteristics_filepath = r''
# name of sheet in file containing species names
characteristics_sheet = ''
# name of column containing species names
names_column = ''

# filepath of folder containing all BLAST reports
file_loc = r''
# preamble to search for at the beginning of all file names (optional)
file_prefix = ''
# suffix to search for at the end of all file names (optional)
file_suffix = ''
# string to search for within all file names (optional)
file_string = ''

# filepath of folder to put output file
output_folder = r''

#----------------------------------------------------------------
# get the species characteristics from AM3.D180

characteristics_wb = load_workbook(characteristics_filepath)
wb_sheet = characteristics_wb[characteristics_sheet].values
wb_columns = next(wb_sheet)[0:]
characteristics_df = pd.DataFrame(wb_sheet, columns = wb_columns)

# get the list of (manually generated) species names from the data frame
sp_names_man = characteristics_df[names_column]

# add lists for the errors, and all exons that were BLASTed against
temp_df = pd.DataFrame(np.empty((len(sp_names_man), 26), dtype=object), 
                       columns=['Errors', 'SRB Exon A (fg)', 'SRB Exon A (ft)', 'SRB Exon A (pg)', 'SRB Exon A (pt)', 'SRB Exon B', 'SRB Exon C', 
                                'ZF Exon 1', 'ZF Exon 2', 'ZF Exon 3', 'ZF Exon 4', 'ZF Exon 5', 'ZF Exon 6', 'ZF Exon 7', 'ZF Exon 8', 'ZF Exon 9', 'ZF Exon 10', 
                                'Chicken Exon 1', 'Chicken Exon 2', 'Chicken Exon 3', 'Chicken Exon 4', 'Chicken Exon 5', 'Chicken Exon 6', 'Chicken Exon 7', 'Chicken Exon 8', 'Chicken Exon 9',])
large_df = pd.concat([characteristics_df, temp_df], axis = 1)

# start putting together final data frame
shiny_df = pd.DataFrame(np.empty((len(sp_names_man), 14), dtype=object), 
                        columns=['Exon A (start)', 'Exon A (full)', 'Exon B', 'Exon C',
                                 'Exon 1', 'Exon 2', 'Exon 3', 'Exon 4', 'Exon 5',
                                 'Exon 6', 'Exon 7', 'Exon 8', 'Exon 9', 'Exon 10'])

#################################################################
### GET INFORMATION FROM BLAST REPORT
# get the following:
    # for each exon, the seq ID, strand ID, e_value, % identity & quality control
    # for exons C, 1 and 10, also the start and end sequence values and the start and end sequences
    # but it's easier to do this for all of them too
# get this for every species in the species list


#----------------------------------------------------------------
# for every species, find the BLAST report in 'Data Repository'

dr_files = [file_path for _, _, file_path in os.walk(file_loc)] # get the names of all files
dr_filenames = dr_files[0] #to get a list instead of a list of lists

for s in range(0, len(sp_names_man)):
    
    # look for the species in the names of the data repository files
    for dr in dr_filenames:
        
        # reset variables
        seq_length = None
        
        # if the species name is found in the file
        # and it has the format 'file_prefix ----- file_string ----- file_suffix'      
        if (sp_names_man[s] in dr) and (file_string in dr) and dr.startswith(file_prefix) and dr.endswith(file_suffix):
            current_BLAST_report = open(os.path.join(file_loc, dr))
            full_lines = current_BLAST_report.readlines()
            current_BLAST_report.close()
            
            #-----------------------------------------------------------
            # get the information from that species's BLAST report        
    
            # first, DETERMINE THE BLAST FORMAT
            # if the report is blank
       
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
            try:
                if BLAST_format == 'a' and ' '.join([full_lines[9].strip().split()[0], full_lines[9].strip().split()[1]]) != sp_names_man[s]: 
                    if not sp_names_man[s] == 'Apteryx mantelli': # put in exception for A. mantelli, because its BLAST report has the species as A. australis mantelli
                            continue
                elif BLAST_format == 'b' and ' '.join([full_lines[19].strip().split()[1], full_lines[19].strip().split()[2]]) != sp_names_man[s]: continue 
                elif BLAST_format == 'c' and ' '.join([full_lines[23].strip().split()[1], full_lines[23].strip().split()[2]]) != sp_names_man[s]: continue
            except:
                large_df.loc[s, 'Errors'] = 'could not verify species name'
            
            # now GET THE INFORMATION 
            # by going through and searching for each exon individually
            # and saving the list in the appropriate column
            
            # ZF exons
            large_df.iat[s, 22] = examine_report('Query #2: ZF exon 1', 'Query= ZF exon 1\n', 'could not find start of ZF exon 1', 'could not find end of ZF exon 1', 'multiple sig alignments for ZF exon 1', 'no sig alignments for ZF exon 1', 0)
            large_df.iat[s, 23] = examine_report('Query #3: ZF exon 2', 'Query= ZF exon 2\n', 'could not find start of ZF exon 2', 'could not find end of ZF exon 2', 'multiple sig alignments for ZF exon 2', 'no sig alignments for ZF exon 2', large_df.iat[s, 22][7])
            large_df.iat[s, 24] = examine_report('Query #4: ZF exon 3', 'Query= ZF exon 3\n', 'could not find start of ZF exon 3', 'could not find end of ZF exon 3', 'multiple sig alignments for ZF exon 3', 'no sig alignments for ZF exon 3', large_df.iat[s, 23][7])
            large_df.iat[s, 25] = examine_report('Query #5: ZF exon 4', 'Query= ZF exon 4\n', 'could not find start of ZF exon 4', 'could not find end of ZF exon 4', 'multiple sig alignments for ZF exon 4', 'no sig alignments for ZF exon 4', large_df.iat[s, 24][7])
            large_df.iat[s, 26] = examine_report('Query #6: ZF exon 5', 'Query= ZF exon 5\n', 'could not find start of ZF exon 5', 'could not find end of ZF exon 5', 'multiple sig alignments for ZF exon 5', 'no sig alignments for ZF exon 5', large_df.iat[s, 25][7])
            large_df.iat[s, 27] = examine_report('Query #7: ZF exon 6', 'Query= ZF exon 6\n', 'could not find start of ZF exon 6', 'could not find end of ZF exon 6', 'multiple sig alignments for ZF exon 6', 'no sig alignments for ZF exon 6', large_df.iat[s, 26][7])
            large_df.iat[s, 28] = examine_report('Query #8: ZF exon 7', 'Query= ZF exon 7\n', 'could not find start of ZF exon 7', 'could not find end of ZF exon 7', 'multiple sig alignments for ZF exon 7', 'no sig alignments for ZF exon 7', large_df.iat[s, 27][7])
            large_df.iat[s, 29] = examine_report('Query #9: ZF exon 8', 'Query= ZF exon 8\n', 'could not find start of ZF exon 8', 'could not find end of ZF exon 8', 'multiple sig alignments for ZF exon 8', 'no sig alignments for ZF exon 8', large_df.iat[s, 28][7])
            large_df.iat[s, 30] = examine_report('Query #10: ZF exon 9', 'Query= ZF exon 9\n', 'could not find start of ZF exon 9', 'could not find end of ZF exon 9', 'multiple sig alignments for ZF exon 9', 'no sig alignments for ZF exon 9', large_df.iat[s, 29][7])
            large_df.iat[s, 31] = examine_report('Query #11: ZF exon 10', 'Query= ZF exon 10\n', 'could not find start of ZF exon 10', 'could not find end of ZF exon 10', 'multiple sig alignments for ZF exon 10', 'no sig alignments for ZF exon 10', large_df.iat[s, 30][7])
            
            # chicken exons
            large_df.iat[s, 32] = examine_report('Query #13: chicken exon 1', 'Query= chicken exon 1\n', 'could not find start of chicken exon 1', 'could not find end of chicken exon 1', 'multiple sig alignments for chicken exon 1', 'no sig alignments for chicken exon 1', large_df.iat[s, 31][7])
            large_df.iat[s, 33] = examine_report('Query #14: chicken exon 2', 'Query= chicken exon 2\n', 'could not find start of chicken exon 2', 'could not find end of chicken exon 2', 'multiple sig alignments for chicken exon 2', 'no sig alignments for chicken exon 2', large_df.iat[s, 32][7])
            large_df.iat[s, 34] = examine_report('Query #15: chicken exon 3', 'Query= chicken exon 3\n', 'could not find start of chicken exon 3', 'could not find end of chicken exon 3', 'multiple sig alignments for chicken exon 3', 'no sig alignments for chicken exon 3', large_df.iat[s, 33][7])
            large_df.iat[s, 35] = examine_report('Query #16: chicken exon 4', 'Query= chicken exon 4\n', 'could not find start of chicken exon 4', 'could not find end of chicken exon 4', 'multiple sig alignments for chicken exon 4', 'no sig alignments for chicken exon 4', large_df.iat[s, 34][7])
            large_df.iat[s, 36] = examine_report('Query #17: chicken exon 5', 'Query= chicken exon 5\n', 'could not find start of chicken exon 5', 'could not find end of chicken exon 5', 'multiple sig alignments for chicken exon 5', 'no sig alignments for chicken exon 5', large_df.iat[s, 35][7])
            large_df.iat[s, 37] = examine_report('Query #18: chicken exon 6', 'Query= chicken exon 6\n', 'could not find start of chicken exon 6', 'could not find end of chicken exon 6', 'multiple sig alignments for chicken exon 6', 'no sig alignments for chicken exon 6', large_df.iat[s, 36][7])
            large_df.iat[s, 38] = examine_report('Query #19: chicken exon 7', 'Query= chicken exon 7\n', 'could not find start of chicken exon 7', 'could not find end of chicken exon 7', 'multiple sig alignments for chicken exon 7', 'no sig alignments for chicken exon 7', large_df.iat[s, 37][7])
            large_df.iat[s, 39] = examine_report('Query #20: chicken exon 8', 'Query= chicken exon 8\n', 'could not find start of chicken exon 8', 'could not find end of chicken exon 8', 'multiple sig alignments for chicken exon 8', 'no sig alignments for chicken exon 8', large_df.iat[s, 38][7])
            large_df.iat[s, 40] = examine_report('Query #21: chicken exon 9', 'Query= chicken exon 9\n', 'could not find start of chicken exon 9', 'could not find end of chicken exon 9', 'multiple sig alignments for chicken exon 9', 'no sig alignments for chicken exon 9', large_df.iat[s, 39][7])

            # non-coding exons
            large_df.iat[s, 16] = examine_report('Query #23: SRB exon A (transcriptome_full)', 'Query= SRB exon A (transcriptome_full)\n', 'could not find start of SRB exon A (transcriptome_full)', 'could not find end of SRB exon A (transcriptome_full)', 'multiple sig alignments for SRB exon A (transcriptome_full)', 'no sig alignments for SRB exon A (transcriptome_full)', large_df.iat[s, 31][7])
            large_df.iat[s, 17] = examine_report('Query #24: SRB exon A (genome_full)', 'Query= SRB exon A (genome_full)\n', 'could not find start of SRB exon A (genome_full)', 'could not find end of SRB exon A (genome_full)', 'multiple sig alignments for SRB exon A (genome_full)', 'no sig alignments for SRB exon A (genome_full)', large_df.iat[s, 16][7])
            large_df.iat[s, 18] = examine_report('Query #25: SRB exon A (transcriptome_start)', 'Query= SRB exon A (transcriptome_start)\n', 'could not find start of SRB exon A (transcriptome_start)', 'could not find end of SRB exon A (transcriptome_start)', 'multiple sig alignments for SRB exon A (transcriptome_start)', 'no sig alignments for SRB exon A (transcriptome_start)', large_df.iat[s, 17][7])
            large_df.iat[s, 19] = examine_report('Query #26: SRB exon A (genome_start)', 'Query= SRB exon A (genome_start)\n', 'could not find start of SRB exon A (genome_start)', 'could not find end of SRB exon A (genome_start)', 'multiple sig alignments for SRB exon A (genome_start)', 'no sig alignments for SRB exon A (genome_start)', large_df.iat[s, 18][7])
            large_df.iat[s, 20] = examine_report('Query #27: SRB exon B', 'Query= SRB exon B\n', 'could not find start of SRB exon B', 'could not find end of SRB exon B', 'multiple sig alignments for SRB exon B', 'no sig alignments for SRB exon B', large_df.iat[s, 19][7])
            large_df.iat[s, 21] = examine_report('Query #28: SRB exon C', 'Query= SRB exon C\n', 'could not find start of SRB Exon C', 'could not find end of SRB Exon C', 'multiple sig alignments for SRB Exon C', 'no sig alignments for SRB Exon C', large_df.iat[s, 20][7])
            
            ###################################################################
            ### LOOK FOR THE PRESENCE OF EACH EXON
            #and, for each exon present, add the e-value(s) from the exon to the list
            status_list = []
            cut_sl = []
           
            
            # go through each column and determine the state of that exon (or part of exon)
            # based on the list of hits that were previously generated
            # and a significance level for e given above (variable significant_e)
            for e in range(16, 41):
                e_values = []
                current_cell = large_df.iat[s, e]
                
                # go through the current cell and get any e-values
                # or return '-' if the exon is missing
                
                if current_cell[6][0] == 'missing': e_values = ['-']
                else:
                                    
                    for h in range(0, len(current_cell[6])):
                        
                        # if the hit was found, add its e-value to the list of e-values
                        if current_cell[6][h] == 'found': e_values.append(current_cell[1][h])
                        elif current_cell[6][h] == 'error': e_values = ['error'] # if an error has occurred, this is invalid
 
                # add the e-values to the status_list
                status_list.append(e_values)
            
            # then go through the list of statuses and collapse duplicate exons
            # prioritising the species with the most e-values, and, if this is equal, the zebra finch exons/transcriptomic sequences
            
            for g in [0, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]:
                
                # for single exons, just add to revised list
                if g == 4 or g == 5 or g == 15:
                    cut_sl.append(status_list[g])
                
                # collapse exon A
                elif g == 0 or g == 2: cut_sl.append(checkExonSeniority(status_list[g], status_list[g+1]))
                
                # otherwise collapse coding exon
                else: cut_sl.append(checkExonSeniority(status_list[g], status_list[g+10]))
        
            # add to output df
            for sh in range(0, len(cut_sl)):
                
                if len(cut_sl[sh]) == 1: shiny_df.iat[s, sh] = cut_sl[sh][0]
                elif len(cut_sl[sh])> 1:
                    cell_value = ''
                    for sm in range(0, len(cut_sl[sh])):
                        if sm > 0: cell_value = cell_value + '; '
                        cell_value = cell_value + str(cut_sl[sh][sm])
                    shiny_df.iat[s, sh] = cell_value
            
##############################################################################
### SAVE OUTPUT DATA FRAME

output_df = pd.concat([characteristics_df, shiny_df], axis = 1)

#ask for input for name of data frame
print('What would you like to call your data frame?')
df_name = input()

df_filepath = os.path.join(output_folder, df_name)

output_df.to_csv(df_filepath)