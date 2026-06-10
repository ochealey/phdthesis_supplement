# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a list of the names of all species
        NOTE: any BLAST reports for species not found in this list will be ignored
    - a folder containing all BLAST reports. 
        The BLAST reports can be optionally further defined by requiring a prefix, suffix or text within the name, or text to exclude.
        All files that fulfil these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - finds all files that match the user-provided inputs
    - checks that each BLAST report is for a species in the provided list
        NOTE: removes Psittacus timneh from list of names, as contamination was found
        NOTE: has a built-in exception for Apteryx mantelli, as the BLAST report is for A. australis mantelli
    - within those files, searches for all exons of CYP2J19 and classes them as missing, non-significant, present, or multiple
        NOTE: concatenates chicken & zebra finch exons by taking the highest value (multiple > present > non-significant > missing)

Outputs:
    - a CSV table of the exon classifications for each of the exons of CYP2J19 in each species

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

def examine_report(searchA, searchB, starting_line):    
    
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
# COMPARING TWO QUERY SEQUENCES TO CHECK IF AN EXON IS PRESENT
# with the hierarchy multiple > present > not significant > missing

def checkExonSeniority(resultA, resultB):
    
    status = 'senerror'
    
    if resultA == 'sumerror' or resultB == 'sumerror': pass # if an error has occurred, the check is invalid
    elif resultA == 'multiple' or resultB == 'multiple': status = 'multiple'
    elif resultA == 'present' or resultB == 'present': status = 'present'
    elif resultA == 'non-sig' or resultB == 'non-sig': status = 'non-sig'
    elif resultA == 'missing' or resultB == 'missing': status = 'missing'
    
    return status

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
# string to exclude within all file names (optional)
file_no = '' # put '' to ignore

# filepath of folder to put output file
output_folder = r''

#----------------------------------------------------------------
# get the species characteristics from AM3.D180
characteristics_wb = load_workbook(characteristics_filepath)
wb_sheet = characteristics_wb[characteristics_sheet].values
wb_columns = next(wb_sheet)[0:]
characteristics_df = pd.DataFrame(wb_sheet, columns = wb_columns)
characteristics_df = characteristics_df[characteristics_df[names_column].str.contains('Psittacus timneh') == False] # remove Psittacus timneh, as it does not give a valid result
characteristics_df.reset_index(drop = True, inplace = True) # renumber rows

# get the list of (manually generated) species names from the data frame
sp_names_man = characteristics_df[names_column]

# add lists for the errors, and all exons that were BLASTed against
temp_df = pd.DataFrame(np.empty((len(sp_names_man), 25), dtype=object), 
                       columns=['SRB Exon A (fg)', 'SRB Exon A (ft)', 'SRB Exon A (pg)', 'SRB Exon A (pt)', 'SRB Exon B', 'SRB Exon C', 
                                'ZF Exon 1', 'ZF Exon 2', 'ZF Exon 3', 'ZF Exon 4', 'ZF Exon 5', 'ZF Exon 6', 'ZF Exon 7', 'ZF Exon 8', 'ZF Exon 9', 'ZF Exon 10', 
                                'Chicken Exon 1A', 'Chicken Exon 2', 'Chicken Exon 3', 'Chicken Exon 4', 'Chicken Exon 5', 'Chicken Exon 6', 'Chicken Exon 7', 'Chicken Exon 8', 'Chicken Exon 9',])
large_df = pd.concat([characteristics_df, temp_df], axis = 1)

# start putting together final data frame
shiny_df = pd.DataFrame(np.empty((len(sp_names_man), 15), dtype=object), 
                        columns=['Exon A (start)', 'Exon A (full)', 'Exon B', 'Exon C',
                                 'Exon 1A', 'Exon 1', 'Exon 2', 'Exon 3', 'Exon 4', 'Exon 5',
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
        if (sp_names_man[s] in dr) and (file_string in dr) and dr.startswith(file_prefix) and dr.endswith(file_suffix) and (not file_no in dr or file_no=='ignore'):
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
            # in this case, assume the species name is okay
            try:
                if BLAST_format == 'a' and ' '.join([full_lines[9].strip().split()[0], full_lines[9].strip().split()[1]]) != sp_names_man[s]: 
                    if not sp_names_man[s] == 'Apteryx mantelli': # put in exception for A. mantelli, because its BLAST report has the species as A. australis mantelli
                            continue
                elif BLAST_format == 'b' and ' '.join([full_lines[19].strip().split()[1], full_lines[19].strip().split()[2]]) != sp_names_man[s]: continue 
                elif BLAST_format == 'c' and ' '.join([full_lines[23].strip().split()[1], full_lines[23].strip().split()[2]]) != sp_names_man[s]: continue
            except: pass
            
            # now GET THE INFORMATION 
            # by going through and searching for each exon individually
            # and saving the list in the appropriate column
            
            # ZF exons
            large_df.iat[s, 21] = examine_report('Query #2: ZF exon 1', 'Query= ZF exon 1\n', 0)
            large_df.iat[s, 22] = examine_report('Query #3: ZF exon 2', 'Query= ZF exon 2\n', large_df.iat[s, 21][7])
            large_df.iat[s, 23] = examine_report('Query #4: ZF exon 3', 'Query= ZF exon 3\n', large_df.iat[s, 22][7])
            large_df.iat[s, 24] = examine_report('Query #5: ZF exon 4', 'Query= ZF exon 4\n', large_df.iat[s, 23][7])
            large_df.iat[s, 25] = examine_report('Query #6: ZF exon 5', 'Query= ZF exon 5\n', large_df.iat[s, 24][7])
            large_df.iat[s, 26] = examine_report('Query #7: ZF exon 6', 'Query= ZF exon 6\n', large_df.iat[s, 25][7])
            large_df.iat[s, 27] = examine_report('Query #8: ZF exon 7', 'Query= ZF exon 7\n', large_df.iat[s, 26][7])
            large_df.iat[s, 28] = examine_report('Query #9: ZF exon 8', 'Query= ZF exon 8\n', large_df.iat[s, 27][7])
            large_df.iat[s, 29] = examine_report('Query #10: ZF exon 9', 'Query= ZF exon 9\n', large_df.iat[s, 28][7])
            large_df.iat[s, 30] = examine_report('Query #11: ZF exon 10', 'Query= ZF exon 10\n', large_df.iat[s, 29][7])
            
            # chicken exons
            large_df.iat[s, 31] = examine_report('Query #13: chicken exon 1', 'Query= chicken exon 1\n', large_df.iat[s, 30][7])
            large_df.iat[s, 32] = examine_report('Query #14: chicken exon 2', 'Query= chicken exon 2\n', large_df.iat[s, 31][7])
            large_df.iat[s, 33] = examine_report('Query #15: chicken exon 3', 'Query= chicken exon 3\n', large_df.iat[s, 32][7])
            large_df.iat[s, 34] = examine_report('Query #16: chicken exon 4', 'Query= chicken exon 4\n', large_df.iat[s, 33][7])
            large_df.iat[s, 35] = examine_report('Query #17: chicken exon 5', 'Query= chicken exon 5\n', large_df.iat[s, 34][7])
            large_df.iat[s, 36] = examine_report('Query #18: chicken exon 6', 'Query= chicken exon 6\n', large_df.iat[s, 35][7])
            large_df.iat[s, 37] = examine_report('Query #19: chicken exon 7', 'Query= chicken exon 7\n', large_df.iat[s, 36][7])
            large_df.iat[s, 38] = examine_report('Query #20: chicken exon 8', 'Query= chicken exon 8\n', large_df.iat[s, 37][7])
            large_df.iat[s, 39] = examine_report('Query #21: chicken exon 9', 'Query= chicken exon 9\n', large_df.iat[s, 38][7])

            # non-coding exons
            large_df.iat[s, 15] = examine_report('Query #23: SRB exon A (transcriptome_full)', 'Query= SRB exon A (transcriptome_full)\n', large_df.iat[s, 30][7])
            large_df.iat[s, 16] = examine_report('Query #24: SRB exon A (genome_full)', 'Query= SRB exon A (genome_full)\n', large_df.iat[s, 15][7])
            large_df.iat[s, 17] = examine_report('Query #25: SRB exon A (transcriptome_start)', 'Query= SRB exon A (transcriptome_start)\n', large_df.iat[s, 16][7])
            large_df.iat[s, 18] = examine_report('Query #26: SRB exon A (genome_start)', 'Query= SRB exon A (genome_start)\n', large_df.iat[s, 17][7])
            large_df.iat[s, 19] = examine_report('Query #27: SRB exon B', 'Query= SRB exon B\n', large_df.iat[s, 18][7])
            large_df.iat[s, 20] = examine_report('Query #28: SRB exon C', 'Query= SRB exon C\n', large_df.iat[s, 19][7])
            
            ###################################################################
            ### LOOK FOR THE PRESENCE OF EACH EXON
            # and designate as missing (not in BLAST report), not significant (in BLAST report but below required e_value),
            # present (single significant hit present) or multiple (multiple hits present, significant or not)
            significant_e = 1e-10
            status_list = []
            cut_sl = []
            exon_status = 'error'
            
            # go through each column and determine the state of that exon (or part of exon)
            # based on the list of hits that were previously generated
            # and a significance level for e given above (variable significant_e)
            for e in range(15, 40):
                
                current_cell = large_df.iat[s, e]
                # determine the status and add to a list
                exon_status = summariseQueryResult(current_cell, significant_e)
                status_list.append(exon_status)
            
            # then go through the list of statuses and collapse duplicate exons
            # with the hierarchy multiple > present > not significant > missing
            
            for g in [0, 2, 4, 5, 16, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]:
                
                # for single exons, just add to revised list
                if g == 4 or g == 5 or g == 16 or g == 6 or g == 15:
                    cut_sl.append(status_list[g])
                
                # collapse exon A
                elif g == 0 or g == 2: cut_sl.append(checkExonSeniority(status_list[g], status_list[g+1]))
                
                # otherwise collapse coding exon
                else: cut_sl.append(checkExonSeniority(status_list[g], status_list[g+10]))
        
            # add to output df
            for sh in range(0, len(cut_sl)):
                shiny_df.iat[s, sh] = cut_sl[sh]

##############################################################################
### SAVE OUTPUT DATA FRAME

output_df = pd.concat([characteristics_df, shiny_df], axis = 1)

#ask for input for name of data frame
print('What would you like to call your data frame?')
df_name = input()

df_filepath = os.path.join(output_folder, df_name)

output_df.to_csv(df_filepath)