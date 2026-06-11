# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - XLSX file containing a dataframe with columns including:
        - a list of all species names
        - whether the species shows ketocarotenoid-based red colouration
            NOTE: this can be left blank if not wanted in the final table (column will still be there).
        - the orders of all species
            NOTE: this can be left blank if not wanted in the final table (column will still be there).
    - CSV file containing a list of names to change or remove (e.g. if the name in the BLAST report does
        not match up to the list of species)
    - a folder containing all BLAST reports.
        The BLAST reports can be optionally further defined by requiring a prefix or suffix, or text to exclude. All files that fulfil 
            these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
    - the significance level (e-value) for hits in the BLAST report
        NOTE: hits in the BLAST report with higher e-values will be ignored
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - finds all files that match the user-provided inputs
    - checks that the BLAST report is for a species in the provided list
        NOTE: has a built-in exception for Apteryx mantelli, as the BLAST report is for A. australis mantelli
        NOTE: removes Psittacus timneh from list of names, as contamination was found
    - changes any species names or removes species as requested by the user    
    - for each report, searches for all T. guttata exons, chicken exon 1A and E. orix exons B & C
    - classifies each exon as missing, non-significant, present or multiple and gets the significant hits
        If any T. guttata exons 2-9 are non-significant or missing (ie not available), the corresponding G. gallus exon is used if
            it has a significant hit
    - for each pair of exons, checks if their hits are on the same strand, in the correct orientation; if so, calculates the distance(s)
        between them, not including the exons themselves
        NOTE: negative values will still be calculated if they fulfil the above requirements.
        NOTE: does handle multiple hits on a given strand if: a) the upstream & downstream hits alternate; b) the exons are not 
            overlapping. This may be conservative compared to a manual assessment. Multiple values for the same region will be listed in 
            separate rows. There is an option to add in a warning for multiple hits; this is currently commented out due to high number 
            of warnings.
        NOTE: The following errors are thrown in some cases where no result could be found:
            - missing exon: one or both exons are missing
            - non-sig exon: one or both exons did not have any significant hits
            - ID error: the hits for the exons were not on strands with the same sequence ID
            - strand error: the hits for the exons were on different strands (e.g. Plus/Plus vs PLus/Minus)

Outputs:
    - XLSX table of the distance(s) between all introns from exons B-10 of CYP2J19 (including C-1A & 1A-1), not including region C-1
        The order of each species and whether it shows ketocarotenoid-based red colouration is also included.
        NOTE: the tables are provided in both stacked and unstacked format

"""

import os
import pandas as pd
import numpy as np

#==============================================================================
# CHECK IF THE SPECIES HAS ALREADY BEEN CALCULATED PREVIOUSLY
# returns True if the subject is present in the list

def find_duplicate(check_list, subject):
    
    duplicate = False
    
    for c in check_list:
        if subject == c:
            duplicate = True
    
    return(duplicate)

#==============================================================================
# GET COLOUR OF SPECIES
# from dataframe derived from Excel Workbook

def getSpeciesColoration(species_name, sp_df):
    
    colour = 'error'
    
    # find the correct row in the dataframe
    for s in range(0, len(sp_df)):
        
        if sp_df.loc[s, character_names] == species_name:
            
            # and get the colour from that row
            colour = sp_df.loc[s, colour_column]
            return colour
    
    return colour

#==============================================================================
# GET PASSERINE VS NON-PASSERINE DISCTINCTION
# from dataframe derived from Excel Workbook

def getOrderDesignation(species_name, sp_df):
    
    order_des = 'error'
    
    # find the correct row in the dataframe
    for s in range(0, len(sp_df)):
        
        if sp_df.loc[s, character_names] == species_name:
            
            # and get the order from that row
            order_des = sp_df.loc[s, order_column]
            return order_des

    return order_des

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

#==============================================================================
# ADD A NEW ROW TO THE STACKED DATA FRAME
# which contains the appropriate species name and colour, and is otherwise blank

def addNewRow(species_name, species_colour, order_des):
    
    spnames_list.append(species_name)
    lengthB_list.append(None)
    lengthC_list.append(None)
    length1A_list.append(None)
    length1_list.append(None)
    length2_list.append(None)
    length3_list.append(None)
    length4_list.append(None)
    length5_list.append(None)
    length6_list.append(None)
    length7_list.append(None)
    length8_list.append(None)
    length9_list.append(None)          
    red_list.append(species_colour)
    order_list.append(order_des)
    notes_list.append(None)
    
#==============================================================================
# APPEND THE SEQUENCE LENGTH TO THE CORRECT LIST
# once in the stacked database, and once in the unstacked database
# if there is already an entry in the stacked database for that intron
# create a new row

def appendSeqLength(seq_length, list_location, species_name, species_colour, order_des):
    
    if list_location == 0:
        allintron_list.append('B to C')        
        if lengthB_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        lengthB_list[-1] = seq_length
    
    elif list_location == 1:
        allintron_list.append('C to 1A')        
        if lengthC_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        lengthC_list[-1] = seq_length
        
    elif list_location == 2:
        allintron_list.append('1A to 1')        
        if length1A_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length1A_list[-1] = seq_length

    elif list_location == 3:
        allintron_list.append('1 to 2')        
        if length1_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length1_list[-1] = seq_length

    elif list_location == 4:
        allintron_list.append('2 to 3')        
        if length2_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length2_list[-1] = seq_length

    elif list_location == 5:
        allintron_list.append('3 to 4')        
        if length3_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length3_list[-1] = seq_length

    elif list_location == 6:
        allintron_list.append('4 to 5')        
        if length4_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length4_list[-1] = seq_length

    elif list_location == 7:
        allintron_list.append('5 to 6')        
        if length5_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length5_list[-1] = seq_length

    elif list_location == 8:
        allintron_list.append('6 to 7')        
        if length6_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length6_list[-1] = seq_length

    elif list_location == 9:
        allintron_list.append('7 to 8')        
        if length7_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length7_list[-1] = seq_length

    elif list_location == 10:
        allintron_list.append('8 to 9')        
        if length8_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length8_list[-1] = seq_length

    elif list_location == 11:
        allintron_list.append('9 to 10')        
        if length9_list[-1] != None: addNewRow(species_name, species_colour, order_des)
        length9_list[-1] = seq_length
    
    alllength_list.append(seq_length)
    allred_list.append(sp_colour)
    allorder_list.append(order_des)

#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath for XLSX file containing species information
characteristics_filepath = r''
# name of sheet in file containing species information
character_sheet = ''
# name of column containing species names
character_names = ''
# name of column containing species colouration
colour_column = ''
# name of column containing orders
order_column = ''

# filepath of file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
changes_filepath = r''
old_column = '' # name of column containing old names to change/exclude
new_column = '' # name of column containing new names - will exclude species if left blank

# filepath of folder containing all BLAST reports
file_loc = r''
# preamble to search for at the beginning of all file names (optional)
file_prefix = ''
# suffix to search for at the end of all file names (optional)
file_suffix = ''
# string to exclude within all file names (optional)
file_no = '' # put '' to ignore

# significance level for BLAST results (higher e-values will be ignored)
significant_e = 1e-10

# filepath of folder to put output file
output_folder = r''

#==============================================================================
# CREATE LISTS FOR LATER DATA FRAMES

spnames_list = []
lengthB_list = []
lengthC_list = []  
length1A_list = []    
length1_list = []
length2_list = []
length3_list = []      
length4_list = []
length5_list = []
length6_list = []      
length7_list = []
length8_list = []
length9_list = []          
red_list = []
order_list = []
notes_list=[]

allred_list = []
allorder_list = []
alllength_list = []
allintron_list = []

#==============================================================================
#==============================================================================
# READ IN SPECIES NAMES & COLOURS
# from AM3.D180

characteristics_df = pd.read_excel(characteristics_filepath, character_sheet, usecols = [character_names, colour_column, order_column])

# and read in list of species with names to change (ignored here) or to remove
changes_df = pd.read_csv(changes_filepath)

#==============================================================================
#==============================================================================
# READ IN REPORT
#note: files will be read in in random order

directory = os.listdir(file_loc)
for f in directory:
    
    # if the file has the format 'file_prefix ----- file_suffix' without file_no
    if f.startswith(file_prefix) and (file_no=='' or not file_no in f) and f.endswith(file_suffix):

        #reset variables
        sequenceID1 = 'errorA'
        sequenceIDC = 'errorB'
        strand1 = 'errorC'
        strandC = 'errorD'
        start1 = 'errorE'
        end1 = 'errorF'
        startC = 'errorG'
        endC = 'errorH'
        seq_length = None
        
        current_filepath = os.path.join(file_loc, f)
        current_doc = open(current_filepath)
        full_lines = current_doc.readlines()
        current_doc.close()
        
        # check if report is blank
        
        #----------------------------------------------------------------------
        #get formatting of BLAST report -> will then be used later on to decide 
        #how many lines to go down to find each thing
        
        # if the report is blank
        if len(full_lines) == 0:
            species_name = ' '.join([f.strip().split()[3], f.strip().split()[4]])
            
            # check that the species has not previously been assessed
            if find_duplicate(spnames_list, species_name) == True: continue
            else:     
                
                sp_colour = getSpeciesColoration(species_name, characteristics_df) # get colour of species
                order_des = getOrderDesignation(species_name, characteristics_df) # determine whether species is a passerine
                addNewRow(species_name, sp_colour, order_des)
            
        # the three expected formats
        elif full_lines[0].startswith('RID:'):
            BLAST_format = 'a'
        elif full_lines[0] == 'BLASTN 2.11.0+\n' and full_lines[3].strip().split()[1] == 'Stephen':
            BLAST_format = 'c'
        elif full_lines[0] == 'BLASTN 2.11.0+\n' and full_lines[1].strip().split()[1] == 'Zheng':
            BLAST_format = 'b'
            
        # otherwise, if there is some other format
        else: 
            species_name = ' '.join([f.strip().split()[3], f.strip().split()[4]])
            
            # check that the species has not previously been assessed
            if find_duplicate(spnames_list, species_name) == True: continue
            else:   
                
                sp_colour = getSpeciesColoration(species_name, characteristics_df) # get colour of species
                order_des = getOrderDesignation(species_name, characteristics_df) # determine whether species is a passerine
                addNewRow(species_name, sp_colour, order_des)

        #----------------------------------------------------------------------
        # GET SPECIES NAME
        
        if BLAST_format == 'a': 
            try:
                species_name = ' '.join([full_lines[9].strip().split()[0], full_lines[9].strip().split()[1]])
                if species_name == 'Apteryx australis': species_name = 'Apteryx mantelli' # exceptions for A mantelli
                elif species_name == 'UNVERIFIED_CONTAM: Psittacus': continue # and for Psittacus timneh, which is invalid
            except: # if ZF exon 1 is not present, then the first option will not work -> default to title of report
                species_name = ' '.join([f.strip().split()[3], f.strip().split()[4]])
        elif BLAST_format == 'b': 
            try:
                species_name = ' '.join([full_lines[19].strip().split()[1], full_lines[19].strip().split()[2]])
            except: # if ZF exon 1 is not present, then the first option will not work -> default to title of report
                species_name = ' '.join([f.strip().split()[3], f.strip().split()[4]])        
        elif BLAST_format == 'c': 
            try:
                species_name = ' '.join([full_lines[23].strip().split()[1], full_lines[23].strip().split()[2]])
            except: # if ZF exon 1 is not present, then the first option will not work -> default to title of report
                species_name = ' '.join([f.strip().split()[3], f.strip().split()[4]])        

        # remove species not in the species list (i.e. turtles)
        sp_found = False
        for s in range(0, len(characteristics_df)):
            if species_name == characteristics_df.loc[s, character_names]:
                sp_found = True
        if sp_found == False: continue

        # and remove species that are marked as to be removed in the changes file
        bad_sp = False
        for c in range(0, len(changes_df)):
           if species_name == changes_df.loc[c, old_column] and pd.isnull(changes_df.loc[c, new_column]): 
               bad_sp = True
        if bad_sp == True: continue
       
        sp_colour = getSpeciesColoration(species_name, characteristics_df) # get colour of species
        order_des = getOrderDesignation(species_name, characteristics_df) # determine whether species is a passerine
        
        # check that the species has not previously been assessed
        if find_duplicate(spnames_list, species_name) == True: continue
        else:    
            addNewRow(species_name, sp_colour, order_des)

 
        #----------------------------------------------------------------------
        # GET DATA FROM ALL ZF EXONS AND SRB EXON B & C AND CHICKEN EXON 1A
        # and from the chicken exons if the ZF exons are missing
        
        data1 = examine_report('Query #2: ZF exon 1', 'Query= ZF exon 1\n', 0)
        data1A = examine_report('Query #13: chicken exon 1', 'Query= chicken exon 1\n', 0)
        data2 = examine_report('Query #3: ZF exon 2', 'Query= ZF exon 2\n', data1[7])
        data3 = examine_report('Query #4: ZF exon 3', 'Query= ZF exon 3\n', data2[7])
        data4 = examine_report('Query #5: ZF exon 4', 'Query= ZF exon 4\n', data3[7])
        data5 = examine_report('Query #6: ZF exon 5', 'Query= ZF exon 5\n', data4[7])
        data6 = examine_report('Query #7: ZF exon 6', 'Query= ZF exon 6\n', data5[7])
        data7 = examine_report('Query #8: ZF exon 7', 'Query= ZF exon 7\n', data6[7])
        data8 = examine_report('Query #9: ZF exon 8', 'Query= ZF exon 8\n', data7[7])
        data9 = examine_report('Query #10: ZF exon 9', 'Query= ZF exon 9\n', data8[7])
        data10 = examine_report('Query #11: ZF exon 10', 'Query= ZF exon 10\n', data9[7])
        dataB = examine_report('Query #27: SRB exon B', 'Query= SRB exon B\n', data10[7])
        dataC = examine_report('Query #28: SRB exon C', 'Query= SRB exon C\n', dataB[7])
        
        # if any of the ZF exons 2-9 are non-significant (in BLAST report, but below required e_value) or missing (not in BLAST report)
        # then get the corresponding chicken exon *if* it has a significant hit (or, if the ZF exon is missing, a non-significant hit)
        # there is no chicken exon 10, and chicken exon 1 is exon 1A
        
        exon_status2 = summariseQueryResult(data2, significant_e)
        if exon_status2 == 'non-sig' or exon_status2 == 'missing': 
            dataCh = examine_report('Query #14: chicken exon 2', 'Query= chicken exon 2\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data2 = dataCh
                elif exon_statusC == 'non-sig' and exon_status2 == 'missing': data2 = dataCh

        exon_status3 = summariseQueryResult(data3, significant_e)
        if exon_status3 == 'non-sig' or exon_status3 == 'missing': 
            dataCh = examine_report('Query #15: chicken exon 3', 'Query= chicken exon 3\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data3 = dataCh
                elif exon_statusC == 'non-sig' and exon_status3 == 'missing': data3 = dataCh

        exon_status4 = summariseQueryResult(data4, significant_e)
        if exon_status4 == 'non-sig' or exon_status4 == 'missing': 
            dataCh = examine_report('Query #16: chicken exon 4', 'Query= chicken exon 4\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data4 = dataCh
                elif exon_statusC == 'non-sig' and exon_status4 == 'missing': data4 = dataCh

        exon_status5 = summariseQueryResult(data5, significant_e)
        if exon_status5 == 'non-sig' or exon_status5 == 'missing': 
            dataCh = examine_report('Query #17: chicken exon 5', 'Query= chicken exon 5\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data5 = dataCh
                elif exon_statusC == 'non-sig' and exon_status5 == 'missing': data5 = dataCh

        exon_status6 = summariseQueryResult(data6, significant_e)
        if exon_status6 == 'non-sig' or exon_status6 == 'missing': 
            dataCh = examine_report('Query #18: chicken exon 6', 'Query= chicken exon 6\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data6 = dataCh
                elif exon_statusC == 'non-sig' and exon_status6 == 'missing': data6 = dataCh

        exon_status7 = summariseQueryResult(data7, significant_e)
        if exon_status7 == 'non-sig' or exon_status7 == 'missing': 
            dataCh = examine_report('Query #19: chicken exon 7', 'Query= chicken exon 7\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data7 = dataCh
                elif exon_statusC == 'non-sig' and exon_status7 == 'missing': data7 = dataCh

        exon_status8 = summariseQueryResult(data8, significant_e)
        if exon_status8 == 'non-sig' or exon_status8 == 'missing': 
            dataCh = examine_report('Query #20: chicken exon 8', 'Query= chicken exon 8\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data8 = dataCh
                elif exon_statusC == 'non-sig' and exon_status8 == 'missing': data8 = dataCh

        exon_status9 = summariseQueryResult(data9, significant_e)
        if exon_status9 == 'non-sig' or exon_status9 == 'missing': 
            dataCh = examine_report('Query #21: chicken exon 9', 'Query= chicken exon 9\n', data10[7])
            exon_statusC = summariseQueryResult(dataCh, significant_e)
            if exon_statusC != 'missing':
                if exon_statusC != 'non-sig': data9 = dataCh
                elif exon_statusC == 'non-sig' and exon_status9 == 'missing': data9 = dataCh

        # then get the statuses of the other exons
        exon_statusB = summariseQueryResult(dataB, significant_e)
        exon_statusC = summariseQueryResult(dataC, significant_e)
        exon_status1 = summariseQueryResult(data1, significant_e)
        exon_status1A = summariseQueryResult(data1A, significant_e)
        exon_status10 = summariseQueryResult(data10, significant_e)
        
        data_list = [dataB, dataC, data1A, data1, data2, data3, data4, data5, data6, data7, data8, data9, data10]
        status_list = [exon_statusB, exon_statusC, exon_status1A, exon_status1, exon_status2, exon_status3, exon_status4, exon_status5, exon_status6, exon_status7, exon_status8, exon_status9, exon_status10]

        #-----------------------------------------------------------------------------
        # GET DISTANCE BETWEEN EACH PAIR OF ADJACENT EXONS

        for d in range(0, len(data_list) - 1):

            # get data & statuses for the exons upstream & downstream of the intron
            data_front = data_list[d]
            data_back = data_list[d+1]
            exon_front = status_list[d]
            exon_back = status_list[d+1]
            
            seq_length = 'error'                
            
            # skip over any species that are missing, non-significant, or have thrown an error, and put a note in the relevant cell:
            if exon_front == 'missing' or exon_back == 'missing':
                seq_length = 'missing exon'
                appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
            
            elif exon_front == 'sumerror' or exon_back == 'sumerror':
                seq_length = 'error'
                appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
            
            elif exon_front == 'non-sig' or exon_back == 'non-sig':
                seq_length = 'non-sig exon'
                appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
            
            #------------------------------------------------------------------
            # first, if there is only one (significant) hit for exons C and 1
            elif exon_front == 'present' and exon_back == 'present':
              
                # get the sequence ID, strand, start and end values for the significant exon
                # (if there is only one hit, this is just the values for that exon)
                if len(data_front[0]) == 1:
                    seq_IDfront = data_front[0][0]
                    strand_front = data_front[5][0]
                    start_front = data_front[3][0]
                    end_front = data_front[4][0]
    
                elif len(data_front[0]) > 1:
                    for y in range(0, len(data_front[0])):
                        if data_front[1][y] <= significant_e:
                            seq_IDfront = data_front[0][y]
                            strand_front = data_front[5][y]
                            start_front = data_front[3][y]
                            end_front = data_front[4][y]
                            break
                
                if len(data_back[0]) == 1:
                    seq_IDback = data_back[0][0]
                    strand_back = data_back[5][0]
                    start_back = data_back[3][0]
                    end_back = data_back[4][0]
    
                elif len(data_back[0]) > 1:
                    for y in range(0, len(data_back[0])):
                        if data_back[1][y] <= significant_e:
                            seq_IDback = data_back[0][y]
                            strand_back = data_back[5][y]
                            start_back = data_back[3][y]
                            end_back = data_back[4][y]

                # check their seqIDs are the same
                if seq_IDfront == seq_IDback:                

                    # check their strands are the same
                    if strand_front == strand_back:
                    
                        # then get the sequence length, and append to the list
                        if strand_front == 'Plus/Plus': 
                            seq_length = start_back - end_front
                            appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
                        elif strand_front == 'Plus/Minus': 
                            seq_length = start_front - end_back
                            appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
                    else: 
                        seq_length = 'strand error'
                        appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
                else: 
                    seq_length = 'ID error'
                    appendSeqLength(seq_length, d, species_name, sp_colour, order_des)
                        
            #------------------------------------------------------------------            

            # or, where there are multiple sequences
            elif exon_front == 'multiple' or exon_back == 'multiple':
                
                # CURRENTLY LEFT OUT DUE TO NUMBER OF RESULTS - print a warning the *first* time only (ie when exon_front has multiple hits), so that I can check that these ones were done correctly
                # get exon number
                # if d == 0: front_exon = 'B'
                #elif d == 1: front_exon = 'C'
                #else: front_exon = str(d - 1)
                       
                #print('Warning: there are multiple hits for exon ' + front_exon + ' of ' + species_name + '!')
                
                # create (or reset) dataframe to test strand numbers for multiple sequences
                seqinfo_df = pd.DataFrame(columns=['Sequence ID', 'Exon', 'Strand', 'Start', 'End'])

                #get the information for each significant hit for both exons (sequence ID, strand, start, end)
                for n in [data_back, data_front]:
                    for o in range(0, len(n[0])):
                        # if the hit is significant, append the hit to the sequence info data frame
                        if n[1][o] <= significant_e:
                            
                            if (n == data_back).all(): exon = 'back'
                            elif (n == data_front).all(): exon = 'front'
                            
                            seqinfo_temp = pd.DataFrame([[n[0][o], exon, n[5][o], n[3][o], n[4][o]]],
                                                        columns = ['Sequence ID', 'Exon', 'Strand', 'Start', 'End'])
                            seqinfo_df = pd.concat([seqinfo_df, seqinfo_temp])
                
                # check if the number of significant hits on each strand match up for the two exons
                hitfreq_df = seqinfo_df.groupby(['Sequence ID', 'Exon']).size().reset_index(name='Frequency') # create a data frame with the number of values for each instance where sequence ID & exon are the same
                warning_list = []
                
                for p in range(0, len(hitfreq_df)): # for each row
                    for q in range(0, len(hitfreq_df)): # check against all other rows
                        
                        if hitfreq_df.iat[q, 0] == hitfreq_df.iat[p, 0]: # if the sequence IDs are the same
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
                        if cut_matchedhit.loc[v, 'Exon'] == 'back' and cut_matchedhit.loc[v+1, 'Exon'] == 'front': 
                            if cut_matchedhit.loc[v, 'Strand'] == 'Plus/Minus' and cut_matchedhit.loc[v, 'End'] >= cut_matchedhit.loc[v+1, 'Start']: # if this is the sequence to get, and the two exons overlap
                                gap_exists = False
                                break
                        elif cut_matchedhit.loc[v, 'Exon'] == 'front' and cut_matchedhit.loc[v+1, 'Exon'] == 'back': 
                            if cut_matchedhit.loc[v, 'Strand'] == 'Plus/Plus' and cut_matchedhit.loc[v, 'End'] >= cut_matchedhit.loc[v+1, 'Start']: # if this is the sequence to get, and the two exons overlap
                                gap_exists = False
                                break
                        else: 
                            alternating = False
                            break
                        
                    if alternating and gap_exists: # if they do alternate and there are gaps between all exons as expected
                        
                        # calculate the distances between each valid pair of exons
                        for w in range(0, len(cut_matchedhit), 2):
                            seq_length = cut_matchedhit.loc[w+1, 'Start'] - cut_matchedhit.loc[w,'End']
                            appendSeqLength(seq_length, d, species_name, sp_colour, order_des)

#==============================================================================
#==============================================================================
# CREATE DATA FRAMES

#create dictionary for insertions (stacked)
insertions_dict = {'Species Name':spnames_list, 'Intron Length B to C':lengthB_list, 'Intron Length C to 1A':lengthC_list, 
                   'Intron Length 1A to 1':length1A_list, 'Intron Length 1 to 2':length1_list, 
                   'Intron Length 2 to 3':length2_list, 'Intron Length 3 to 4':length3_list,'Intron Length 4 to 5':length4_list,
                   'Intron Length 5 to 6':length5_list,'Intron Length 6 to 7':length6_list,'Intron Length 7 to 8':length7_list,
                   'Intron Length 8 to 9':length8_list,'Intron Length 9 to 10':length9_list,
                   'Red Coloration':red_list, 'Order':order_list, 'Notes':notes_list}

# create dictionary for insertions (unstacked)
unsinsertions_dict = {'Intron': allintron_list, 'Length': alllength_list, 'Red Coloration': allred_list, 'Order': allorder_list}


insertions_df = pd.DataFrame(insertions_dict) #create data frame for stacked data frame
unsinsertions_df = pd.DataFrame(unsinsertions_dict) # create dataframe for unstacked dataframe

#sort stacked data frame alphabetically
insertions_sorted = insertions_df.sort_values('Species Name')

#ask for input for name of data frame workbook
df_name = ''
while df_name.strip().split('.')[-1] != 'xlsx':
    print('What would you like to call your data frames?')
    df_name = input()
df_filepath = os.path.join(output_folder, df_name)

# create an excel workbook to put the two spreadsheets in
with pd.ExcelWriter(df_name) as writer:
    insertions_sorted.to_excel(writer, sheet_name = 'Stacked')
    unsinsertions_df.to_excel(writer, sheet_name = 'Unstacked')
