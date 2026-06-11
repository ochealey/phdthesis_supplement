# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - a folder containing all BLAST reports.
        The BLAST reports can be optionally further defined by requiring a prefix or suffix, or text to exclude. All files that fulfil 
            these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
    - CSV file containing a list of names to change or remove
    - optionally, XLSX file containing a list of all species to include
        NOTE: species not in this list will be excluded. The file can contain additional species without a BLAST report.
        NOTE: names will be changed BEFORE checking against this list
    - queries to search for in the BLAST reports for the upstream and downstream exons
        Multiple queries can be given for each exon. The program has only been tested with mutually exclusive queries, i.e. queries
            never present together in the same BLAST report; queries present together in the same BLAST report may cause issues.
    - the significance level (e-value) for hits in the BLAST report
        NOTE: hits in the BLAST report with higher e-values will be ignored
    - the separator to add between errors in the error column (e.g. ;)
        NOTE: spaces will NOT be automatically included
    - a folder to put the output file
    - a name to give the final file
To change inputs, see USER INPUTS section.

Then:
    - finds all files that match the user-provided inputs
    - changes any species names or removes species as requested by the user
    - checks that the BLAST report is for a species in the provided list
    - for each report, searches for the upstream & downstream exon using the queries provided
    - classifies each exon as missing, non-significant, present or multiple and gets the significant hits
        NOTE: Significant hits across both queries will be collated. Multiple queries present in the same BLAST report has not been 
            tested and may not work.
    - checks if the hits for the upstream & downstream exon are on the same strand, in the correct orientation; if so, retrieves the
        sequence between the upstream & downstream exon (inclusive) from Entrez; if so, calculates the distance(s) between them, not 
        including the exons themselves
        NOTE: negative values will still be calculated if they fulfil the above requirements, with a warning
        NOTE: does handle multiple hits on a given strand if: a) the upstream & downstream hits alternate; b) the exons are not 
            overlapping. This may be conservative compared to a manual assessment. There is an option to add in a warning for multiple 
            hits; this is  currently commented out due to high number of warnings.

Outputs:
    - CSV table of the distance(s) between the upstream and downstream exon, and the NCBI nucleotide ID, start and end bp, and 
        alignment of the sequence in which the exons were found (and so the distance calculated)
        
"""

import os
import pandas as pd
import numpy as np

#==============================================================================
# GET THE NAMES OF A COLUMN OF A DATA FRAME AND RETURN IT

def get_column_name(data_frame, contents):
    
    # get the column containing species names
    print('Please give the name of the column containing', contents)
    exists = False
    
    while exists == False:
        print('Enter text now:')
        column_name = input()
        
        try:
            data_frame[column_name]
            exists = True
        except:
            print('That column name does not exist.')
    
    return(column_name)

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
        
        if sp_df.loc[s, 'Binomial Name'] == species_name:
            
            # and get the colour from that row
            colour = sp_df.loc[s, 'Possible Ketocarotenoid Coloration?']
            return colour
    
    return colour

#==============================================================================
# GET PASSERINE VS NON-PASSERINE DISCTINCTION
# from dataframe derived from Excel Workbook

def getOrderDesignation(species_name, sp_df):
    
    order_des = 'error'
    
    # find the correct row in the dataframe
    for s in range(0, len(sp_df)):
        
        if sp_df.loc[s, 'Binomial Name'] == species_name:
            
            # and get the order from that row
            order_des = sp_df.loc[s, 'Order']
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
# takes: a list of search queries to be checked sequentially
# (ie if the first exon is not found, then the second exon is checked)
# and a starting position in the report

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
# ADD NEW ERROR TO ERROR MESSAGE
# separator must include any spaces between error messages

def addError(previous_error, new_error, separator):
    
    if previous_error == None:
        return(new_error)
    else:
        return(previous_error + separator + new_error)

#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath of folder containing all BLAST reports
directory = r''
# preamble to search for at the beginning of all file names (optional)
file_prefix = ''
# suffix to search for at the end of all file names (optional)
file_suffix = ''
# string to exclude within all file names (optional)
file_no = '' # put '' to ignore

# filepath of CSV file containing species names to change
# and to exclude (by leaving the column with the new name blank)
# file has two columns - a column of original names which must match the name in the length files, 
    # and a column for new names
changes_filepath = r''
# filename of file containing species names to change
changes_filename = ''
origname_col = '' # name of column containing old names to change/exclude
newname_col = '' # name of column containing new names - will exclude species if left blank

# filepath for XLSX file containing all species to include (optional)
species_filepath = r''
# filepath for XLSX file containing all species to include (optional); 'n/a' to ignore
species_filename = ''
species_sheet = '' # name of sheet in file containing species names
name_col = '' # name of column containing species names

# list of query/queries to search for for upstream exon
upexon_query = ['', '']
# list of query/queries to search for for downstream exon
downexon_query = ['', '']

# significance level for BLAST results (higher e-values will be ignored)
significant_e = 1e-10

# separator to add between errors (e.g. comma, semicolon). Any spaces will also need to be added!
error_sep = '; '

# filepath of folder to put output file
save_folder = r''
# name of final file
save_name = ''

#==============================================================================
# CREATE LISTS FOR LATER DATA FRAME & READ IN DATAFRAMES

spnames_list = []
distances_list = []      
ID_list = []
start_list = []
end_list = []
strands_list = []
errors_list = []
notes_list=[]

if species_filename != 'n/a':
    species_file = os.path.join(species_filepath, species_filename)
    species_df = pd.read_excel(species_file, species_sheet, usecols = [name_col])
    
if changes_filename != 'n/a':
    changes_file = os.path.join(changes_filepath, changes_filename)
    changes_df = pd.read_csv(changes_file)

#==============================================================================
#==============================================================================
# READ IN REPORT
#note: files will be read in in random order

for f in os.listdir(directory):
    
    if f.startswith(file_prefix) and f.endswith(file_suffix) and (file_no=='' or not file_no in f):

        #reset variables
        downe_sequenceID = 'errorA'
        upe_sequenceID = 'errorB'
        downe_strand = 'errorC'
        upe_strand = 'errorD'
        downe_start = 'errorE'
        downe_end = 'errorF'
        upe_start = 'errorG'
        upe_end = 'errorH'
        seq_length = None
        
        current_filepath = os.path.join(directory, f)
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
                spnames_list.append(species_name)
                distances_list.append(None)
                ID_list.append(None)
                start_list.append(None)
                end_list.append(None)
                strands_list.append(None)
                errors_list.append('blank report')
                notes_list.append(None)
                continue
            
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
                spnames_list.append(species_name)
                distances_list.append(None)
                ID_list.append(None)
                start_list.append(None)
                end_list.append(None)
                strands_list.append(None)
                errors_list.append('incorrect formatting')
                notes_list.append(None)
                continue

 
        #----------------------------------------------------------------------
        # GET SPECIES NAME
        
        if BLAST_format == 'a': 
            try:
                species_name = ' '.join([full_lines[9].strip().split()[0], full_lines[9].strip().split()[1]])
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

        # and remove species that are marked as to be removed in the changes file
        # or change their names as directed in the changes file
        if changes_filename != 'n/a':
            bad_sp = False
            for c in range(0, len(changes_df)):
               if species_name == changes_df.loc[c, origname_col]: 
                   if pd.isnull(changes_df.loc[c, newname_col]):
                       bad_sp = True
                   else: species_name = changes_df.loc[c, newname_col]
                   
            if bad_sp == True: continue
                
        # remove species not in the species list
        if species_filename != 'n/a':
            sp_found = False
            for s in range(0, len(species_df)):
                if species_name == species_df.loc[s, name_col]:
                    sp_found = True
            if sp_found == False: continue

        # check that the species has not previously been assessed
        if find_duplicate(spnames_list, species_name) == True: continue
        else:    
            spnames_list.append(species_name)
            distances_list.append(None)
            ID_list.append(None)
            start_list.append(None)
            end_list.append(None)
            strands_list.append(None)
            errors_list.append(None)
            notes_list.append(None)
        
        #----------------------------------------------------------------------
        # GET DATA FROM DOWNSTREAM EXON
        # according to significance level
        
        downexon_data = examine_report(downexon_query, 0)
        downexon_status = summariseQueryResult(downexon_data, significant_e)
        downe_sighits = significantValuesOnly(downexon_data, significant_e)
        
        if downexon_status == 'sumerror':
            errors_list[-1] = 'error retrieving downstream exon'
            continue
        elif downexon_status == 'non-sig':
            errors_list[-1] = 'no significant hits for downstream exon'
        elif downexon_status == 'missing':
            errors_list[-1] = 'missing value for downstream exon'
        elif downexon_status == 'multiple': 
            errors_list[-1] = 'multiple significant hits for downstream exon'
        
        
        #----------------------------------------------------------------------
        # GET DATA FROM UPSTREAM EXON
        # according to significance level


        upexon_data = examine_report(upexon_query, 0)
        upexon_status = summariseQueryResult(upexon_data, significant_e)
        upe_sighits = significantValuesOnly(upexon_data, significant_e)

        if upexon_status == 'sumerror':
            errors_list[-1] = addError(errors_list[-1], 'error retrieving upstream exon', error_sep)
            continue
        elif upexon_status == 'non-sig':
            errors_list[-1] = addError(errors_list[-1], 'no significant hits for upstream exon', error_sep)
        elif upexon_status == 'missing':
            errors_list[-1] = addError(errors_list[-1], 'missing value for upstream exon', error_sep)
        elif upexon_status == 'multiple': 
            errors_list[-1] = addError(errors_list[-1], 'multiple significant hits for upstream exon', error_sep)


        #-----------------------------------------------------------------------------
        # GET DISTANCE BETWEEN EXONS
        
        seq_length = 'error'
        
        # skip species with missing or non-significant exons
        if upexon_status == 'missing' or upexon_status == 'non-sig' or upexon_status == 'sumerror' or downexon_status == 'missing' or downexon_status == 'non-sig' or downexon_status == 'sumerror':
            continue
   
        # first, if there is only one (significant) hit for exons C and 1
        elif downexon_status == 'present' and upexon_status == 'present':
            
            # get the sequence ID, strand, start and end values for the significant exons
            # (should only be a single set of values, so throw an error if not)
            if len(upe_sighits[0]) > 1 or len(downe_sighits[0]) > 1:
                print('Warning! Significant values for ' + species_name + ' may be being ignored!')
            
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
                ID_list[-1] = upe_sequenceID
                
                # check their strands are the same
                if upe_strand == downe_strand:
                    strands_list[-1] = upe_strand
                    
                    # then get the sequence length, depending on how the query and sequence are aligned
                    if upe_strand == 'Plus/Plus':
                        seq_length = downe_start - upe_end
                        start_list[-1] = upe_end
                        end_list[-1] = downe_start
                        distances_list[-1] = seq_length
                    elif upe_strand == 'Plus/Minus':
                        seq_length = upe_start - downe_end
                        start_list[-1] = downe_end
                        end_list[-1] = upe_start
                        distances_list[-1] = seq_length

                    # and put in a warning if the length is negative
                    if seq_length < 0:
                        errors_list[-1] = addError(errors_list[-1], 'negative length', error_sep)
                
                else:
                    errors_list[-1] = addError(errors_list[-1], 'opposite or missing strands', error_sep)
                            
            else:                    
                if downe_sequenceID.startswith('error'):
                    errors_list[-1] = addError(errors_list[-1], 'could not find sequence ID for downstream exon', error_sep)
                elif upe_sequenceID.startswith('error'):
                    errors_list[-1] = addError(errors_list[-1], 'could not find sequence ID for upstream exon', error_sep)
                else:
                    errors_list[-1] = addError(errors_list[-1], 'sequence IDs for upstream & downstream exon do not match', error_sep)
                    
            if distances_list[-1] == None and errors_list[-1] == None:
                errors_list[-1] = addError(errors_list[-1], 'distances could not be calculated', error_sep)

        elif downexon_status == 'multiple' or upexon_status == 'multiple':

            # OPTIONAL - MAY PRODUCE A VERY LARGE NUMBER OF HITS 
            # print a warning when there are multiple hits, so that I can check that these ones were done correctly
            
            #print('Warning: there are multiple hits for one or more exons in ' + species_name + '!')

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
                        break
                
                if alternating and gap_exists: # if they do alternate and there are gaps between all exons as expected
                
                    # calculate the distances between each valid pair of exons
                    for w in range(0, len(cut_matchedhit), 2):
                        
                            
                            # add a new row if this one is already filled
                            if strands_list[-1] != None:
                                spnames_list.append(species_name)
                                distances_list.append(None)
                                ID_list.append(None)
                                start_list.append(None)
                                end_list.append(None)
                                strands_list.append(None)
                                errors_list.append(errors_list[-1]) # copy previous errors
                                notes_list.append(None)
                            
                            # input the sequence ID and strand values
                            strands_list[-1] = cut_matchedhit.loc[w, 'Strand']
                            ID_list[-1] = u
                            
                            # then get the sequence length
                            seq_length = cut_matchedhit.loc[w+1, 'Start'] - cut_matchedhit.loc[w, 'End']
                            start_list[-1] = cut_matchedhit.loc[w, 'End']
                            end_list[-1] = cut_matchedhit.loc[w+1, 'Start']
                            distances_list[-1] = seq_length
                            
                            # and put in a warning if the length is negative
                            if seq_length < 0:
                                errors_list[-1] = addError(errors_list[-1],'multiple hits - negative length', error_sep)
                            
            if distances_list[-1] == None and errors_list[-1] == None:
                errors_list[-1] = 'multiple hits; no distance could be calculated'

#==============================================================================
#==============================================================================
# CREATE DATA FRAME

#create dictionary for insertions
insertions_dict = {'Species Name':spnames_list, 'Sequence Distances':distances_list, 
                   'Sequence ID':ID_list, 'Start (bp)':start_list, 
                   'End (bp)':end_list, 'Strand Alignment':strands_list, 'Error':errors_list,
                   'Notes':notes_list}

#create data frame
insertions_df = pd.DataFrame(insertions_dict)

#sort data frame by descending distance length
insertions_sorted = insertions_df.sort_values('Sequence Distances', ascending = False)

# check if save name has CSV on end and if not, add it
if (not save_name.endswith('.csv')): save_name = save_name + '.csv'

df_filepath = os.path.join(save_folder, save_name)

insertions_sorted.to_csv(df_filepath)