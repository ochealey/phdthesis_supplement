# -*- coding: utf-8 -*-
"""
@author: Olivia

Takes as input:
    - a folder containing all BLAST reports. 
        The BLAST reports can be optionally further defined by requiring a prefix or suffix within the name.
        All files that fulfil these conditions will be assumed to be BLAST reports; non-BLAST reports may crash the program.
To change inputs, see USER INPUTS section.

Then:
    - finds all files that match the user-provided inputs
    - within those files, searches for all exons of CYP2J19 and finds the sequence IDs of the strands they are on
    - determines whether any of the hits for exon A have the same sequence ID as any hit for any other exon

Outputs:
    - prints list in terminal of any species in which a match between the sequence IDs of exon A & another exon were found

"""

#==============================================================================
# IMPORTS

import os
import numpy as np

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
#==============================================================================
#==============================================================================
# USER INPUTS

# filepath of folder containing all BLAST reports
file_loc = r''
# preamble to search for at the beginning of all file names (optional)
file_prefix = ''
# suffix to search for at the end of all file names (optional)
file_suffix = ''

#==============================================================================
# READ IN REPORT
#note: files will be read in in random order

directory = os.listdir(file_loc)
for f in directory:
    
    if f.startswith(file_prefix) and f.endswith(file_suffix):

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

            # now GET THE INFORMATION 
            # by going through and searching for each exon individually
            # and saving the list in the appropriate column
            
            # ZF exons
            dataZ1 = examine_report('Query #2: ZF exon 1', 'Query= ZF exon 1\n', 0)
            dataZ2 = examine_report('Query #3: ZF exon 2', 'Query= ZF exon 2\n', dataZ1[7])
            dataZ3 = examine_report('Query #4: ZF exon 3', 'Query= ZF exon 3\n', dataZ2[7])
            dataZ4 = examine_report('Query #5: ZF exon 4', 'Query= ZF exon 4\n', dataZ3[7])
            dataZ5 = examine_report('Query #6: ZF exon 5', 'Query= ZF exon 5\n', dataZ4[7])
            dataZ6 = examine_report('Query #7: ZF exon 6', 'Query= ZF exon 6\n', dataZ5[7])
            dataZ7 = examine_report('Query #8: ZF exon 7', 'Query= ZF exon 7\n', dataZ6[7])
            dataZ8 = examine_report('Query #9: ZF exon 8', 'Query= ZF exon 8\n', dataZ7[7])
            dataZ9 = examine_report('Query #10: ZF exon 9', 'Query= ZF exon 9\n', dataZ8[7])
            dataZ10 = examine_report('Query #11: ZF exon 10', 'Query= ZF exon 10\n', dataZ9[7])
            
            # chicken exons
            dataC1 = examine_report('Query #13: chicken exon 1', 'Query= chicken exon 1\n', dataZ10[7])
            dataC2 = examine_report('Query #14: chicken exon 2', 'Query= chicken exon 2\n', dataC1[7])
            dataC3 = examine_report('Query #15: chicken exon 3', 'Query= chicken exon 3\n', dataC2[7])
            dataC4 = examine_report('Query #16: chicken exon 4', 'Query= chicken exon 4\n', dataC3[7])
            dataC5 = examine_report('Query #17: chicken exon 5', 'Query= chicken exon 5\n', dataC4[7])
            dataC6 = examine_report('Query #18: chicken exon 6', 'Query= chicken exon 6\n', dataC5[7])
            dataC7 = examine_report('Query #19: chicken exon 7', 'Query= chicken exon 7\n', dataC6[7])
            dataC8 = examine_report('Query #20: chicken exon 8', 'Query= chicken exon 8\n', dataC7[7])
            dataC9 = examine_report('Query #21: chicken exon 9', 'Query= chicken exon 9\n', dataC8[7])

            # non-coding exons
            dataA1 = examine_report('Query #23: SRB exon A (transcriptome_full)', 'Query= SRB exon A (transcriptome_full)\n', dataC9[7])
            dataA2 = examine_report('Query #24: SRB exon A (genome_full)', 'Query= SRB exon A (genome_full)\n', dataA1[7])
            dataA3 = examine_report('Query #25: SRB exon A (transcriptome_start)', 'Query= SRB exon A (transcriptome_start)\n', dataA2[7])
            dataA4 = examine_report('Query #26: SRB exon A (genome_start)', 'Query= SRB exon A (genome_start)\n', dataA3[7])
            dataB = examine_report('Query #27: SRB exon B', 'Query= SRB exon B\n', dataA4[7])
            dataC = examine_report('Query #28: SRB exon C', 'Query= SRB exon C\n', dataB[7])

            dataA = [dataA1, dataA2, dataA3, dataA4]
            dataO = [dataZ1, dataZ2, dataZ3, dataZ4, dataZ5, dataZ6, dataZ7, dataZ8, dataZ9, dataZ10, dataC1, dataC2, dataC3, dataC4, dataC5, dataC6, dataC7, dataC8, dataC9, dataB, dataC]
            
            #------------------------------------------------------------------
            # now CHECK DATAO SEQUENCE IDS AGAINST DATAA SEQUENCE IDS
            # ie: do any of the sequence IDs found for exon A match those for any other exon?
            
            # go through every ID in every item in dataA, and every ID in every item in dataO
            for a in dataA:
                for b in range(0, len(a[6])):
                    for o in dataO:
                        for p in range(0, len(o[6])):
                            
                            if len(a[0]) > 0 and len(o[0]) > 0: # (this will not work if the sequence ID list is blank)
                                if a[0][b] == o[0][p]: # if there is a sequence ID match
                                    print('There is a sequence ID match for ' + species_name + '.') # give an output
            
            # then CHECK IF THE GENOMIC SEQUENCES FOR EXON A HAVE ANY MATCHES
            for c in [dataA2, dataA4]:
                if c[6][0] != 'missing':
                    print('There is a hit for a genomic sequence of exon A for ' + species_name + '.')
