# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

NOTE: This program requires BayesTraits. BayesTraits must be saved with the name 'BayesTraitsV4-Threaded.exe'

Takes as input:
    - the name of the group of the group being analysed (e.g. All-Bird), for use in filenames ONLY
    - the cutoff type between insertion/no insertion (e.g. 1000bp Recent Insertions) for use in filenames ONLY
    - the model type: dependent or independent
    - the prior type: uniform (noninformative) or informative
    - a list of any other commands to pass to BayesTraits
        NOTE: a Stones command MUST be included, or the program will crash!
        NOTE: the model type, analysis type, prior type and Run command should NOT be included
    - tab-separated TXT file containing the species' traits suitable for BayesTraits - see the BayesTraits manual for 
        more information
        This can be produced with the 'scoring_1' programs.
        NOTE: this file MUST be in the same location as the BayesTraits program. This is a requirement of BayesTraits.
    - a file containing the tree suitable for BayesTraits - see the BayesTraits manual for more information
        This can be produced with the 'trees' programs.
        NOTE: this file MUST be in the same location as the BayesTraits program. This is a requirement of BayesTraits.
    - the TXT file produced by BayesTraits in the maximum likelihood analysis.
        This will need to be produced directly using the BayesTraits program, with the same traits & tree file - see the
            BayesTraits manual for more information
    - a folder to put the output file
    - optionally, a name for the file to add all the notes & documentation produced during the program    
To change inputs, see USER INPUTS section.

Then:
    - throughout, adds notes to the documentation file, to also be added to by the user when prompted
        NOTE: the file should not be accessed except when prompted, and should be SAVED, then closed BEFORE moving to
            the next prompt. Otherwise, any changes made by the user may not be saved.
    - chooses the priors by:
        - for uniform (noninformative) priors, displaying the minimum and maximum for each prior and asking for a SINGLE
            range for all priors from the user
        - for informative priors, taking, for each prior, the mean from the ML, and calculating the standard deviation 
            as 0.25x the mean
    - runs the Discrete model in BayesTraits with the priors and other provided parameters in BayesTraits and asks the 
        user to check the diagnostics
            A file suitable for directly inputting into Tracer, with file suffix 'Log for Tracer' is also generated.
    - gives the option to change the priors & other commands and rerun until the user is satisfied
    - runs four more runs and asks the user to check the diagnostics
            Files suitable for directly inputting into Tracer, with file suffix 'Log for Tracer' are also generated.
    - gives the option to change the priors & other commands again and rerun until the user is satisfied
    - once a satisfactory set of five runs has been compeleted, extracts the five sets of log marginal likelihoods and 
        calculates the mean and standard deviation
        NOTE: a Stones command MUST be included in the commands given!
    - saves all files in the requested folder
        NOTE: the documentation file can be put in a different location if requested (the name must also be chosen for 
            this)

Outputs:
    - a DOCX file containing documentation of the process, including input added by the user
    - the BayesTraits output files for each run (Log, Schedule and Stones), and a version of the log file suitable 
        for Tracer (Log for Tracer)
    
"""

#===============================================================================================
#===============================================================================================

from datetime import datetime
import docx
import numpy as np
import os
import pandas as pd
import re
import shutil
import subprocess
import sys

#===============================================================================================
#===============================================================================================

# GET VALUES FOR MAXIMUM LIKELIHOOD TO CHOOSE PRIORS
# for uniform priors this is ranges; for informative priors this is means & standard deviations
def getMLVarRange(ML_folder, ML_file, prior_type):
    
    ML_filepath = os.path.join(ML_folder, ML_file)
    
    ML_readfile = open(ML_filepath, 'r')
    lines = ML_readfile.readlines()

    var1_list = []
    var2_list = []
    var3_list = []
    var4_list = []
    result1_list = [] # either min or mean
    result2_list = [] # either max or std

    # determine if this is the dependent or independent model analysis
    if lines[1] == 'Model:                           Discrete: Dependent\n':

        q31_list = []
        q34_list = []
        q42_list = []
        q43_list = []
        
        if lines[38].startswith('Tree No\tLh'):
            for l in range(39, len(lines)):
                
                values = lines[l].split('\t')
                var1_list.append(float(values[2]))
                var2_list.append(float(values[3]))
                var3_list.append(float(values[4]))
                var4_list.append(float(values[5]))
                q31_list.append(float(values[6]))
                q34_list.append(float(values[7]))
                q42_list.append(float(values[8]))
                q43_list.append(float(values[9]))
            
        else: print('Error! File formatted incorrectly.')
        
        names = ['q12', 'q13', 'q21', 'q24', 'q31', 'q34', 'q42', 'q43']
        
        for li in [var1_list, var2_list, var3_list, var4_list, q31_list, q34_list, q42_list, q43_list]:
            
            if prior_type == 'uniform':            
                result1_list.append(min(li))
                result2_list.append(max(li))
            
            elif prior_type == 'informative':
                result1_list.append(np.average(li))

    elif lines[1] == 'Model:                           Discrete: Independent\n':
        
        if lines[34].startswith('Tree No\tLh'):
            for l in range(35, len(lines)):
                
                values = lines[l].split('\t')
                var1_list.append(float(values[2]))
                var2_list.append(float(values[3]))
                var3_list.append(float(values[4]))
                var4_list.append(float(values[5]))
            
        else: print('Error! File formatted incorrectly.')
        
        names = ['alpha1', 'beta1', 'alpha2', 'beta2']
        
        for li in [var1_list, var2_list, var3_list, var4_list]:

            if prior_type == 'uniform':            
                result1_list.append(min(li))
                result2_list.append(max(li))
            
            elif prior_type == 'informative':
                result1_list.append(np.average(li))


    else: print('Error! File formatted incorrectly.')

    # get standard deviations if necessary
    if prior_type == 'informative':
        for mean in result1_list:
            std = mean / 4
            result2_list.append(std)

    # set table titles
    if prior_type == 'uniform':
        title1 = 'Minimum'
        title2 = 'Maximum'
    elif prior_type == 'informative':
        title1 = 'Mean'
        title2 = 'STD'

    results_dict = {'Parameter':names, title1:result1_list, title2:result2_list}
    results_df = pd.DataFrame(results_dict)
    return(results_df)

#==============================================================================
# CONVERT AN INTEGER TO A ROMAN NUMERAL
# adapted from function by Paul M. Winkler in Ascher, D., & Martelli, A. (2002). Python Cookbook. O’Reilly Media, Inc.

def int_to_roman(input):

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
# CONVERT A ROMAN NUMERAL TO AN INTEGER
# adapted from function by Paul M. Winkler in Ascher, D., & Martelli, A. (2002). Python Cookbook. O’Reilly Media, Inc.

def roman_to_int(input):
    
    if not isinstance(input, type("")):
        raise TypeError("expected string, got %s" % type(input))
    input = input.upper(  )
    nums = {'M':1000, 'D':500, 'C':100, 'L':50, 'X':10, 'V':5, 'I':1}
    sum = 0
    for i in range(len(input)):
        try:
            value = nums[input[i]]
            # If the next place holds a larger number, this value is negative
            if i+1 < len(input) and nums[input[i+1]] > value:
                sum -= value
            else: sum += value
        except KeyError:
            raise (ValueError, 'input is not a valid Roman numeral: %s' % input)
   
    # easiest test for validity...
    if int_to_roman(sum) == input:
        return sum
    else:
        raise ValueError('input is not a valid Roman numeral: %s' % input)

#===============================================================================================

# ADD TABLE TO WORD DOCUMENT
# takes a dataframe, and a document to add to
# header and border optional additions

def addTableToDoc(table_df, doc, border_style = 'n/a', add_header = True):
    
    # add extra row for header if requested
    if add_header: head_num = 1
    else: head_num = 0
    
    # add initial table 
    doc_table = doc.add_table(rows=table_df.shape[0] + head_num, cols=table_df.shape[1])
    
    # add border style if requested
    if border_style != 'n/a': doc_table.style = border_style
    
    # add header row if requested
    if add_header:
        header_row = doc_table.rows[0].cells # add header row
        for s in range(0, table_df.shape[1]):
            header_row[s].text = table_df.columns.values.tolist()[s]
    
    for i in range(0, table_df.shape[0]): # add cells
        for j in range(table_df.shape[1]):
            cell = table_df.iat[i,j]
            doc_table.cell(i+head_num, j).text = str(cell)


#===============================================================================================

# FILE AWAY MCMC CHAIN FILES
def fileMCMCfiles(bayestraits_folder, dest_folder, source_doc, run_num, tree_group, cutoff_type, model_type):
    
    # create base title
    if tree_group == '':
        base_title = cutoff_type + " " + model_type.capitalize() + " Model"
    elif cutoff_type == '':
        base_title = tree_group + " " + model_type.capitalize() + " Model"
    else:
        base_title = tree_group + " " + cutoff_type + " " + model_type.capitalize() + " Model"

    # FIND DOCUMENTS
    log_name = source_doc + '.Log.txt'
    schedule_name = source_doc + '.Schedule.txt'
    stones_name = source_doc + '.Stones.txt'

    log_path = 'n/a'
    schedule_path = 'n/a'
    stones_path = 'n/a'

    for root, dirs, files in os.walk(bayestraits_folder):
        for f in files:
            if f == log_name:
                log_path = os.path.join(root, f)
            elif f == schedule_name:
                schedule_path = os.path.join(root, f)
            elif f == stones_name:
                stones_path = os.path.join(root, f)

    if log_path == 'n/a' or schedule_path == 'n/a' or stones_path == 'n/a':
        print('Error! One of the files is not present!')
        sys.exit()

    # RENAME AND MOVE FILES

    # get date string
    todays_date = datetime.now().strftime('%y%m%d')

    # create new names
    new_logname = base_title + ' Run ' + str(run_num) + ' ' + todays_date + ' - MCMC Log.txt'
    new_schedname = base_title + ' Run ' + str(run_num) + ' ' + todays_date + ' - MCMC Schedule.txt'
    new_stonename = base_title + ' Run ' + str(run_num) + ' ' + todays_date + ' - MCMC Stones.txt'
    
    new_logpath = os.path.join(dest_folder, new_logname)

    # move files
    shutil.move(log_path, new_logpath)
    shutil.move(schedule_path, os.path.join(dest_folder, new_schedname))
    shutil.move(stones_path, os.path.join(dest_folder, new_stonename))

    # CREATE LOG FOR TRACER FILE

    # create name and path
    lft_name = base_title + ' Run ' + str(run_num) + ' ' + todays_date + ' - Log for Tracer.txt'
    lft_path = os.path.join(dest_folder, lft_name)

    # copy log file to make log for Tracer file
    shutil.copy2(new_logpath, lft_path)

    # REMOVE FRONT MATTER FROM LOG FOR TRACER

    # open log for Tracer file
    with open(lft_path, 'r') as doc: 
        lines = doc.readlines()
    
    # find line starting with 'Iterations'
    first_line = 0
    
    for l in range(0, len(lines)):
        if lines[l].startswith('Iteration\tLh'):
            first_line = l
    
    # remove everything before this line
    new_lines = lines[first_line:]
    new_text = ''.join(new_lines)
    
    # save as log for Tracer file
    with open(lft_path, 'w') as doc:
        doc.write(new_text)

#===============================================================================================

# DO BAYESTRAITS RUN AND FILE AWAY FILES AND COMMANDS
# for uniform priors: use prior_range = [min, max]
# for informative priors: use dataframe with columns [Name, Mean, Standard Deviation] as the first three columns

def runBayestraits(bayestraits_folder, tree_file, traits_file, user_commands, model_type, prior_type, doc_file, experiment_folder,
                   run_num, tree_group, cutoff_type, prior_range = None, prior_df = None, save_docs = False):
    
    # create list of commands
    if model_type == "independent": model_command = '2\n'
    elif model_type == "dependent": model_command = '3\n'
    
    analysis_command = '2\n' # since this will always be an MCMC chain
    
    all_commands = [model_command, analysis_command]
    for u in range(0, len(user_commands)): # add line breaks to user commands
        current_command = user_commands[u] + '\n'
        all_commands.append(current_command)
    
    if prior_type == 'uniform':
        prior_command = 'PriorAll uniform ' + str(prior_range[0]) + ' ' + str(prior_range[1]) + '\n'
        all_commands.append(prior_command)
    elif prior_type == 'informative':
        for p in range(0, len(prior_df)):
            prior_command = 'Prior ' + str(prior_df.iat[p, 0]) + ' normal ' + str(prior_df.iat[p, 1]) + ' ' + str(prior_df.iat[p,2]) + '\n'
            all_commands.append(prior_command)
    
    all_commands.append('Run') # add run command

    # create temporary file to put commands in
    readin_filepath = os.path.join(bayestraits_folder, 'temp_readin.txt')
    # and add commands
    with open(readin_filepath, 'w') as f:
        f.writelines(all_commands)
    
    # run Bayestraits with tree & traits file from user
    program_filepath = os.path.join(bayestraits_folder, 'BayesTraitsV4-Threaded.exe')
    tree_filepath = os.path.join(bayestraits_folder, tree_file)
    traits_filepath = os.path.join(bayestraits_folder, traits_file)
    readout_filepath = os.path.join(bayestraits_folder, 'temp_readout.txt')
    
    bayes_command = program_filepath + ' ' + tree_filepath + ' ' + traits_filepath + ' > ' + readout_filepath + ' < ' + readin_filepath
    if save_docs == True:
        bayes_line = doc_file.add_paragraph(style='Body Text')
        bayes_line.add_run('\t' + program_filepath + ' ' + tree_filepath + ' ' + traits_filepath + '\n').bold = True # no need to add temp file info; everything relevant will be added separately
    subprocess.run(bayes_command, shell=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # once program is finished, go through and add commands into documentation if requested
    # the output document is extremely structured, so this can be done in part by counting lines
    # exceptions are when the number of lines may change with changing model/prior type

    # also find doc_seed
    doc_seed = 0
    
    with open(readout_filepath) as doc: 
            lines = doc.readlines()
            
            if save_docs == True:
                # first, add the preamble & model of evolution output
                for r in range(0, 18):
                    bayes_line.add_run('\t' + lines[r])
                
                # then add the first user command
                bayes_line.add_run('\t' + all_commands[0]).bold = True # note that all lines come with \n on the end, so add_runs prevents extra line being added
            
                # then add the analysis method output
                for s in range(18, 21):
                    bayes_line.add_run('\t' + lines[s])
            
                # then add the second user command
                bayes_line.add_run('\t' + all_commands[1]).bold = True
                
                # then add the first information output - note that this is of varying length
                # keep looking until States line (included)
                final_t = 0
                for t in range(21, len(lines)):
                    bayes_line.add_run('\t' + lines[t])
                    if lines[t].startswith('     States:'): 
                        final_t = t
                        break
                
                # then add the remaining user commands
                for c in range(2, len(all_commands)):
                    bayes_line.add_run('\t' + all_commands[c]).bold = True
                
                # then add the second information output - note that this is of varying length
                # keep looking until States line (included)
                for u in range(final_t+1, len(lines)):
                    bayes_line.add_run('\t' + lines[u])
                    if lines[u].startswith('     States:'): break

            for l in lines:
                if l.startswith('Seed:'):
                    doc_seed = l.split(' ')[-1]
                    break
        
    # file away files produced
    fileMCMCfiles(bayestraits_folder, experiment_folder, traits_file, run_num, tree_group, cutoff_type, model_type)

    # delete temporary files
    os.remove(readin_filepath)
    os.remove(readout_filepath)
    
    # return seed
    if doc_seed != 0: 
        doc_seed = doc_seed.replace('\n', '')
        return(doc_seed)

#===============================================================================================
# GET LOG MARGINAL LIKELIHOOD FOR A RUN

def getLogMarginalLikelihoods(lml_code, lml_folder = r'C:\Users\Work\Documents\Education (u)\PhD\Lab Work\Lab Notebook\Data Repository'):

    lml_name = lml_code + '.txt'
    lml_path = os.path.join(lml_folder, lml_name)

    # GET LOG MARGINAL LIKELIHOODS
    lml_value = ''

    with open(lml_path) as doc: 
        lines = doc.readlines()
        lml_line = lines[-1]
        
        # check line is correct (should be final one)        
        if lml_line.startswith('Log marginal likelihood:'):
            
            # then add the values
            this_lml = lml_line.split('\t')[1]
            lml_value = float(this_lml.replace('\n', ''))
                
        else: return('Error! Could not find log marginal likelihood for ', lml_code, '!')
    
    return(lml_value)

#===============================================================================================
# FUNCTION TO GET NEW PRIORS IF PRIORS WERE NOT SUITABLE
# takes the document to amend, the type of prior, a table of all previous priors,
    # (for informative priors only) a table of original priors
# requests the new priors
# returns the new range or dataframe of priors

def getNewPriors(doc_name, prior_type, allpriors_df, origpriors_df = pd.DataFrame()):

    # for the uniform priors
    if prior_type == 'uniform':
        # get new range
        new_min = input("Please pick a minimum value for the new distribution range.\n")
        new_max = input("Please pick a maximum value for the new distribution range.\n")

        # and determine if the range is smaller or larger than the last range
        new_range = float(new_max) - float(new_min)
        old_range = float(allpriors_df.loc[allpriors_df.index[-1], 'Maximums']) - float(allpriors_df.loc[allpriors_df.index[-1], 'Minimums'])
        if old_range < new_range: range_direction = 'extend'
        elif new_range < old_range: range_direction = 'reduce'
        
        # and save new range
        newrange_df = pd.DataFrame({'Minimums':[new_min], 'Maximums':[new_max], 'Run Number':run_num, 'Seed':0, 'Run Code':'n/a'})
        allpriors_df = pd.concat([allpriors_df, newrange_df], ignore_index=True, sort=False)

        print('as [   ], I will ' + range_direction + ' the range of the uniform parameters to ' + new_min + ' to ' + new_max)
        rerun_reason = input('Please fill in the gap with an appropriate justification.\n')
        doc_name.add_paragraph('- as ' + rerun_reason + ', I will ' + range_direction + ' the range of the uniform parameters to ' + new_min + ' to ' + new_max)

    # for the informative priors
    elif prior_type == 'informative':

        print(origpriors_df.drop(columns='Parameter')) # print the original means & standard deviations
        newpriors_df = origpriors_df.copy().astype('object')
        newpriors_df['Factor'] = 1.0

        # give the option to multiply the standard deviations of the priors by any factor
        done_command = 'no'
        while done_command == 'no':
            change_parameter = input('Please give the parameter to change the standard deviation of.\n')
            change_factor = input('Please give the factor to multiply the *original* standard deviation by: ')

            # multiply original standard deviation by factor, and note it
            newpriors_df.loc[change_parameter, 'STD'] = newpriors_df.loc[change_parameter, 'STD'] * float(change_factor)
            newpriors_df.loc[change_parameter, 'Factor'] = float(change_factor)

            done_command = input('Are you finished changing parameters? yes/no\n')

        # when done, save the new set of factors
        newpriorrow_df = pd.DataFrame()
        for c in newpriors_df.index:
            newpriorrow_df[c] = [newpriors_df.loc[c, 'Factor']]

        allpriors_df = pd.concat([allpriors_df, newpriorrow_df], ignore_index=True, sort=False)

        print('as [   ], I will rerun the analysis [   ], to see if this improves it')
        rerun_reason = input('Please fill in the first gap with an appropriate justification.\n')
        rerun_change = input('Please fill in the gap with a description of how the parameters have changed.\n')
        doc_name.add_paragraph('- as ' + rerun_reason + ', I will rerun the analysis ' + rerun_change + ', to see if this improves it')

    return(allpriors_df)

#===============================================================================================
# FUNCTION TO NOTE RUN SUCCESS AND CHECK DIAGNOSTICS
# checks ESS, trace plots and truncation
# takes the name of the documentation file, the code for the run
    # whether this is the first run, and (if not the first run) where to save the documentation file to
# gives slightly different explanations for the first and subsequent runs

def checkDiagnostics(doc_name, run_code, first_run=False, doc_file='n/a'):

    # check run
    if first_run:
        doc_name.add_paragraph("- the run progressed without problems, and the log, schedule and stones files were saved in '" + run_code + "', '" + run_code + "' and '" + run_code + "' respectively")
    else:
        doc_name.add_paragraph("- the run again progressed without problems, and the log, schedule and stones files were saved in '" + run_code + "', " + run_code + "' and '" + run_code + "' respectively")
        
    doc_name.add_paragraph("- I also removed the initial information in the log file, making it suitable to be read with Tracer, and saved it in '" + run_code + "'")
    doc_name.add_paragraph()

    if first_run:
        doc_name.add_paragraph("- I will now check the diagnostics on this run, using Tracer, to make sure the range is sensible, before doing the subsequent runs")
    else:
        doc_name.add_paragraph("- I will now recheck the diagnostics on this run, using Tracer")

    print("Please check the diagnostics.")
    
    # check ESS
    run_ESS = input("Please give the smallest ESS.\n")
    ESS_type = input("Please give the ESS type.\n")
    if int(run_ESS) > 400: doc_name.add_paragraph("- the ESSs look fine, with the smallest one being " + run_ESS + " (" + ESS_type + ")")
    elif int(run_ESS) > 200: doc_name.add_paragraph("- the ESSs are all >200, with the smallest one being " + run_ESS + " (" + ESS_type + ")")
    else: 
        print('Please describe the ESSs.')
        md_input = input('- ')
        doc_name.add_paragraph('- ' + md_input)
    
    # check trace
    trace_result = input("Do the trace plots look fine? yes/no\n")
    if trace_result == "yes": doc_name.add_paragraph("- the trace plots look fine")
    else: 
        print('Please describe the trace plots.')
        md_input = input('- ')
        doc_name.add_paragraph('- ' + md_input)
    
    # check marginal density plots
    md_result = input("Are there signs of truncation? yes/no\n")
    if md_result == "no": doc_name.add_paragraph("- the marginal density plots do not show signs of truncation")
    else: 
        print('Please describe the marginal density plots.')
        md_input = input('- ')
        doc_name.add_paragraph('- ' + md_input)

    # unless the first run, provide the option to alter the standard outputs (to better reflect the previous findings)
    
    if first_run == False:
        doc_name.save(doc_file)

        input("Please make any additions or changes to the standard observations in the document. Press enter when done.")

        # DOCUMENT MUST BE RELOADED AFTER THIS
        
#===============================================================================================
# FUNCTION TO GET THE ROW IN TABLE CONTAINING CORRECT PRIOR INFORMATION and justify
# takes the document to record in, table of priors and prior type
# also an option not to output anything to the document
# returns the correct row

def getCorrectPriors(doc_name, prior_table, prior_type, get_priors=True, get_commands=True, silent=False, first_run=False):

    if get_priors:
        display_table = prior_table.drop(columns=['Other Commands', 'Run Code'])
        print(display_table)

        if get_commands==True:        
            for o in range(0, len(prior_table)):
                print(str(o) + ': ' + str(prior_table.loc[o, 'Other Commands']))
     
        if prior_type == 'informative': print('Each number denotes the factor that the original standard deviation will be multiplied by.')
        
        if first_run == False:
            prior_row = int(input('Please give the row number for the correct set of priors & commands.\n'))
            while int(prior_row) < 0 or int(prior_row) > len(prior_table):
                prior_row = int(input('Please give the row number for the correct set of priors & commands.\n'))
        elif first_run == True:
            prior_row = int(input('Please give the row number for the correct set of priors.\n'))
            while int(prior_row) < 0 or int(prior_row) > len(prior_table):
                prior_row = int(input('Please give the row number for the correct set of priors.\n'))
        
        if silent == True: return(prior_row)
        
        # if uniform priors, just get the range
        # and record it
        if prior_type == 'uniform':
                    
            print('Please give the reason for choosing this range (or e.g. "therefore" if self-explanatory given what is already noted).')
            print('- [   ], I will use this range (' + prior_table.iat[prior_row, 0] + ' to ' + prior_table.iat[prior_row, 1] + ') going forward')
            prior_just = input()
            doc_name.add_paragraph('- ' + prior_just + ', I will use this range (' + prior_table.iat[prior_row, 0] + ' to ' + prior_table.iat[prior_row, 1] + ') going forward')
    
            # if informative priors, multiply the original standard deviations by the appropriate factor
        elif prior_type == 'informative':
                
            print('Please give the reason for choosing this set of priors (or e.g. "therefore" if self-explanatory given what is already noted), and describe the set of priors.')
            print('- [   ], I will use [   ] going forward')
            prior_just = input('Please give the reason.\n')
            prior_description = input('Please give an description of the priors\n')
            doc_name.add_paragraph('- ' + prior_just + ', I will use ' + prior_description + ' going forward')
    
    # if there are multiple additional commands, justify which one is used
    if get_commands:
        
        # check if there are multiple unique sets of commands
        finish_loop = False
        for p in range(0, len(prior_table)):
            
            # skip any comparisons with empty values
            try: 
                if pd.isnull(prior_table.at[p, 'Other Commands']): continue
            except: pass
            
            for q in range(p, len(prior_table)):
                
                # skip any comparisons with empty values
                try: 
                    if pd.isnull(prior_table.at[q, 'Other Commands']): continue
                except: pass
                
                # if two of the lists in the table are not equal:            
                if prior_table.at[p, 'Other Commands'] != prior_table.at[q, 'Other Commands'] and finish_loop == False:        
                    finish_loop = True

        # if there are multiple unique values,
        if finish_loop:
        
            # display them, if they have now been previously displayed
            if get_priors==False:        
                for o in range(0, len(prior_table)):
                    print(str(o) + ': ' + str(prior_table.loc[o, 'Other Commands']))
            
            # choose the correct row, if appropriate
            if first_run == True:
                prior_row = int(input('Please give the row number for the correct set of commands.\n'))
                while int(prior_row) < 0 or int(prior_row) > len(prior_table):
                    prior_row = int(input('Please give the row number for the correct set of commands.\n'))

            # and justify the choice
            print('Please justify why you have chosen these commands.')
            print('- as [  ], I will use [  ] going forward.')
            command_reason = input('Please fill in the first gap with an appropriate justification.\n')
            command_description = input('Please fill in the gap with a description of which commands are being used.\n')
            doc_name.add_paragraph('- as ' + command_reason + ', I will use ' + command_description + ' going forward')

        # if there is only one unique value
        elif finish_loop == False:
            
            # give the first row as the correct answer, if appropriate
            if first_run == True:
                prior_row = 0

            # displaying commands & justifying them is not necessary in this case

    doc_name.add_paragraph()

    return(prior_row)

#===============================================================================================
# FUNCTION TO GET NEW ADDITIONAL COMMANDS IF COMMANDS WERE NOT SUITABLE
# takes the current commands (for display purposes) and the document to amend
# and returns a new list of commands as provided by the user

def getOtherCommands(current_commands, doc_name):
    
    print('Current Commands:')
    print(current_commands)
    new_commands = list(input("Please input a comma-separated list of new commands, without spaces:\n").split(','))
    
    print('as [  ], I will rerun the analysis [  ], to see if this improves it')
    rerun_reason = input('Please fill in the first gap with an appropriate justification.\n')
    rerun_change = input('Please fill in the gap with a description of how the commands have changed.\n')
    doc_name.add_paragraph('- as ' + rerun_reason + ', I will rerun the analysis ' + rerun_change + ', to see if this improves it')

    return(new_commands)

#===============================================================================================
#===============================================================================================
#===============================================================================================
#===============================================================================================
#===============================================================================================
# USER INPUT

# name of the group being analysed (e.g. all-bird) - will be used in filenames only
tree_group = ''
# name of the cutoff between insertion/no insertion (e.g. 90th Percentile) - will be used in filenames only
cutoff_type = ''
# name of model - MUST be 'dependent' or 'independent'
model_type = ''
# type of priors - MUST be 'uniform' (noninformative) or 'informative'
prior_type = '' # uniform or informative priors

# a list of all other commands to pass to Bayestraits (e.g. ScaleTrees, Burnin)
# model & analysis type, prior type and run command should NOT be included here; line breaks will be added
# a Stones command MUST be included or the program will crash!
other_commands = ['Stones 100 1000', '']

# tree and traits file must be in Bayestraits folder

# filename of file containing species traits suitable for BayesTraits
traits_file = ""
# filename of file containing tree suitable for BayesTraits
tree_file = ""
# filepath of folder containing traits file, tree file AND BayesTraits program
# if al three are not in the same folder, BayesTraits will not work
bayestraits_folder = r''

# filepath of file containing BayesTraits output from maximum likelihood analysis
ML_folder = r''
# filename of file containing BayesTraits output from maximum likelihood analysis
ML_file = ''

# filepath of folder to put output file
exp_folder = r''

# filepath of file to add documentation & notes during the process (optional)
notes_folder = ''
# filename of file to add documentation & notes during the process (optional)
notes_file = ''
# if notes_file == 'n/a', then this will be ignored and a name generated
# the documentation file will then be put in the same folder as the other files

#===============================================================================================
# create documentation file & format

# if no name provided, create name and save blank placeholder to keep code
if notes_file == 'n/a':
    
    # remove extra spaces if one of the headings is not added
    if tree_group == '':
        notes_file = tree_group + ' ' + cutoff_type + ' '  + model_type.capitalize() + ' Model ' + datetime.now().strftime('%y%m%d') + ' - Readout.docx'
    elif cutoff_type == '':
        notes_file = tree_group + ' ' + model_type.capitalize() + ' Model ' + datetime.now().strftime('%y%m%d') + ' - Readout.docx'
    else:
        notes_file = tree_group + ' ' + cutoff_type + ' '  + model_type.capitalize() + ' Model ' + datetime.now().strftime('%y%m%d') + ' - Readout.docx'
    
    notes_filepath = os.path.join(exp_folder, notes_file)
    documentation = docx.Document()
    documentation.save(notes_filepath)

# otherwise use provided name with no placeholder
else: 
    notes_filepath = os.path.join(notes_folder, notes_file)
    documentation = docx.Document()

# remove extra spacing from main style
style = documentation.styles['Normal']
style.paragraph_format.space_before = 0
style.paragraph_format.space_after = 0

# change font of main style
main_font = documentation.styles['Normal'].font
main_font.name = 'Aptos'

# create style for code
code_style = documentation.styles['Body Text']
code_style.paragraph_format.space_before = 0
code_style.paragraph_format.space_after = 0
code_font = documentation.styles['Body Text'].font
code_font.name = 'Courier'

# also create empty runs dataframe for later
allruns_dict = {}
allruns_df = pd.DataFrame(allruns_dict, columns=['Run', 'Seed', 'Log File', 'Schedule File', 
                                                 'Log File', 'Log File for Tracer', 'All Runs'])
check_runset = False # if True, check priors in step six
#===============================================================================================
# STEP THREE (after ML has been produced)

# save preamble
current_datetime = datetime.now().strftime('%B %d, %Y %#I:%M %p') # TO-DO
date_line = documentation.add_paragraph()
date_line.add_run("[" + current_datetime + "]").bold = True

# add extra preamble if informative priors
# then get means and standard deviations of priors into list to pass to BayesTraits function
if prior_type == 'informative':
    nine_line = documentation.add_paragraph()
    if model_type == 'independent': nine_line.add_run('9. Repeat steps 3-8 for the other set of priors.').italic = True
    if model_type == 'dependent': nine_line.add_run('7. Repeat steps 3 - 6 for the dependent model. ').italic = True

    documentation.add_paragraph()
    
    model_line = documentation.add_paragraph()
    model_line.add_run(model_type.capitalize() + ' Model - Informative Priors').bold = True
    
    documentation.add_paragraph()
    three_line = documentation.add_paragraph()
    three_line.add_run('3. Choose priors for the ' + model_type + ' model').italic = True
    documentation.add_paragraph()

    documentation.add_paragraph('- I looked at the values for each parameter in ML analysis ' + ML_file.strip().split()[2] + ' to determine the mean values that they took:')    
    ML_means = getMLVarRange(ML_folder, ML_file, prior_type)
    ML_means.index = ML_means['Parameter'] # make parameters into index

    # truncate values at 6dp to be in line with previous work done manually
    for m in range(0, len(ML_means)):
        for n in [1, 2]:
            current_value = ML_means.iat[m, n]
            new_value = round(current_value, 6)
            ML_means.iat[m, n] = new_value

    # change column names and add trailing zeros (except for full values)
    show_MLmeans = ML_means.rename(columns={'Mean':'Average', 'STD':'Standard Deviation'}).astype('object')
    for s in show_MLmeans.index:        
        if show_MLmeans.loc[s, 'Average'] % 1 != 0:
            show_MLmeans.loc[s, 'Average'] = "%.6f" %ML_means.loc[s, 'Mean']
        
        if show_MLmeans.loc[s, 'Standard Deviation'] % 1 != 0:
            show_MLmeans.loc[s, 'Standard Deviation'] = "%.6f" %ML_means.loc[s, 'STD']
                                   
    addTableToDoc(show_MLmeans, documentation, border_style = 'Table Grid')
    
    
    zero_means = []
    # and change standard deviation to 0.25 if mean is 0
    for o in ML_means.index:
        if ML_means.loc[o, 'STD'] == 0:
            ML_means.loc[o, 'STD'] = 0.25
            zero_means.append(ML_means.loc[o, 'Parameter'])
    
    # add explanation of change to 0.25 if necessary
    if len(zero_means) == 1: 
        documentation.add_paragraph('- the ' + zero_means[0] + ' values have an average and standard deviation of 0 - since this will not actually produce a Normal distribution, I will change the standard deviation to what it would be if the average was 1 (0.25)')
    elif len(zero_means) > 1:
        for z in range(0, len(zero_means)):
            if z == 0: value_line = zero_means[z]
            elif 0 < z < (len(zero_means) - 1): value_line = value_line + ', ' + zero_means[z]
            elif z == (len(zero_means) - 1): value_line = value_line + ' & ' + zero_means[z]
        
        documentation.add_paragraph('- the ' + value_line + ' values have an average and standard deviation of 0 - since this will not actually produce a Normal distribution, I will change the standard deviation to what it would be if the average was 1 (0.25)')
        
    dist_range = None
    documentation.add_paragraph()

# if uniform priors, get ranges of priors and ask user to decide on overall range
elif prior_type == 'uniform':

    # get ranges in dataframe
    documentation.add_paragraph("- I then looked at the values for each parameter to determine the range of values that they took:")
    ML_ranges = getMLVarRange(ML_folder, ML_file, prior_type)

    # save ranges
    addTableToDoc(ML_ranges, documentation, border_style = 'Table Grid')
    
    # ask user about ranges
    print(ML_ranges)
    ML_min = min(ML_ranges["Minimum"])
    ML_max = max(ML_ranges["Maximum"])
    range_description = "- so the range for all the parameters is " + str(ML_min) + " to " + str(ML_max)
    print(range_description)
    documentation.add_paragraph(range_description)    

    # choose distribution range
    dist_min = input("Please pick a minimum value for the uniform distribution range.\n")
    dist_max = input("Please pick a maximum value for the uniform distribution range.\n")
    
    documentation.add_paragraph()
    documentation.add_paragraph("- I will therefore start off with a uniform distribution with a range of " + dist_min + " to " + dist_max)
    documentation.add_paragraph()
    
    dist_range = [dist_min, dist_max]
    ML_means = None

#===============================================================================================
# STEP FOUR

# print preamble
four_line = documentation.add_paragraph()
four_line.add_run("4. Using these priors, run five independent runs of the MCMC for the " + model_type + " model.").italic = True
date_line = documentation.add_paragraph()
date_line = documentation.add_paragraph("- I then carried out the first run by inputting the following:")

# run Bayestraits
print('Please wait while the first run is generated.') 
run_num = '1'
first_seed = runBayestraits(bayestraits_folder, tree_file, traits_file, other_commands, model_type, prior_type, documentation,
                            exp_folder, run_num, tree_group, cutoff_type, dist_range, ML_means, save_docs = True)

# check run
run_code = cutoff_type + " " + model_type.capitalize() + ' Model Run ' + str(run_num) + ' ' + datetime.now().strftime('%y%m%d')
checkDiagnostics(documentation, run_code, first_run=True)

# decide if current run parameters are suitable
range_decision = input("Are these priors suitable? yes/no\n")
while (range_decision != 'yes') and (range_decision != 'no'):
    range_decision = input("Are these priors suitable? yes/no\n")

commands_decision = input('Are the other commands suitable? yes/no\n')
while (commands_decision != 'yes') and (commands_decision != 'no'):
    commands_decision = input("Are these commands suitable? yes/no\n")

# save the original priors and additional commands
if prior_type == 'uniform':
    test_mins = [dist_min]
    test_maxes = [dist_max]
    testprior_dict = {'Minimums':test_mins, 'Maximums':test_maxes, 'Run Number':run_num, 'Seed':first_seed, 'Run Code':run_code, 'Other Commands':[other_commands]}
    testprior_df = pd.DataFrame(testprior_dict).astype('object')

    currentpriors_df = None

# for the informative priors, give the factor to multiply the standard deviation by
elif prior_type == 'informative':

    testprior_df = pd.DataFrame(columns = ML_means['Parameter'])
    for p in testprior_df.columns:
        testprior_df.loc[0, p] = 1
    testprior_df['Run Number'] = [run_num]
    testprior_df['Seed'] = [first_seed]
    testprior_df['Run Code'] = [run_code]
    testprior_df['Other Commands'] = [other_commands]
    
    currentpriors_df = ML_means.copy().astype('object')

run_num = '1 II'

current_commands = other_commands

# if the parameters is not suitable
while range_decision == "no" or commands_decision == 'no':

    # if the priors are not suitable
    if range_decision == 'no':
        # get new priors
        if prior_type == 'uniform':
            testprior_df = getNewPriors(documentation, prior_type, testprior_df)
            new_dist = [testprior_df.loc[testprior_df.index[-1], 'Minimums'], testprior_df.loc[testprior_df.index[-1], 'Maximums']]
    
        elif prior_type == 'informative':
            testprior_df = getNewPriors(documentation, prior_type, testprior_df, origpriors_df=ML_means)
            new_dist = None
            
            # after getting the new priors, create a table of the current set of priors
            currentpriors_df = ML_means.copy().astype('object')
            for c in currentpriors_df.index:
                currentpriors_df.loc[c, 'STD'] = currentpriors_df.loc[c, 'STD'] * float(testprior_df.loc[testprior_df.index[-1], c])
    
    # if the priors are suitable, repeat the priors
    else:
        if prior_type == 'uniform': 
            
            repeatrange_df = pd.DataFrame({'Minimums':testprior_df.loc[testprior_df.index[-1], 'Minimums'], 'Maximums':testprior_df.loc[testprior_df.index[-1], 'Maximums'], 'Run Number':'n/a', 'Seed':0, 'Run Code':'n/a'}, index=[0])
            testprior_df = pd.concat([testprior_df, repeatrange_df], ignore_index=True, sort=False)
            new_dist = [testprior_df.loc[testprior_df.index[-1], 'Minimums'], testprior_df.loc[testprior_df.index[-1], 'Maximums']]
            
        elif prior_type == 'informative':
            
            new_index = len(testprior_df)
            
            new_row = pd.DataFrame(testprior_df[-1:].values, index=[new_index], columns=testprior_df.columns)
            testprior_df = pd.concat([testprior_df, new_row], ignore_index=True, sort=False)
            
            # remove extraneous information from row
            testprior_df.loc[testprior_df.index[-1], 'Seed'] = 'n/a'
            testprior_df.loc[testprior_df.index[-1], 'Run Code'] = 'n/a'
            testprior_df.loc[testprior_df.index[-1], 'Run Number'] = 'n/a'
            testprior_df.at[testprior_df.index[-1], 'Other Commands'] = []

            new_dist = None

    # if the additional commmands are not suitable
    if commands_decision == 'no':
        # get new additional commands
        other_commands = getOtherCommands(current_commands, documentation)

    # rerun first run of Bayestraits 
    documentation.add_paragraph()
    documentation.add_paragraph("- I then redid the run by inputting the following:")

    print('Please wait while the new run is generated')
    first_seed = runBayestraits(bayestraits_folder, tree_file, traits_file, other_commands, model_type, prior_type, documentation,
                                exp_folder, run_num, tree_group, cutoff_type, new_dist, currentpriors_df, save_docs = True)

    # get new run code
    run_code = cutoff_type + " " + model_type.capitalize() + ' Model Run ' + str(run_num) + ' ' + datetime.now().strftime('%y%m%d')

    # add new information into row
    testprior_df.loc[testprior_df.index[-1], 'Seed'] = first_seed
    testprior_df.loc[testprior_df.index[-1], 'Run Code'] = run_code
    testprior_df.loc[testprior_df.index[-1], 'Run Number'] = run_num
    testprior_df.at[testprior_df.index[-1], 'Other Commands'] = other_commands
    
    # go through diagnostics
    checkDiagnostics(documentation, run_code, doc_file=notes_filepath)
    documentation = docx.Document(notes_filepath)

    # decide if current run parameters are suitable
    print('')
    print('Please input "no" if you would like to change the priors/commands on the next run when prompted.')
    print('If you have chosen a prior-command combination that has previously been run, even if not the immediately previous one, input "yes" to both questions to make your final choice of parameters.')
    range_decision = input("Are you happy with the current priors? yes/no\n")
    while (range_decision != 'yes') and (range_decision != 'no'):
        range_decision = input("Are you happy with the current priors? yes/no\n")
    
    commands_decision = input('Are you happy with the current commands? yes/no\n')
    while (commands_decision != 'yes') and (commands_decision != 'no'):
        commands_decision = input("Are you happy with the current commands? yes/no\n")

    # update run number to next roman numeral
    run_base, run_roman = run_num.strip().split(' ')
    newrun_int = roman_to_int(run_roman) + 1
    run_num = run_base + ' ' + int_to_roman(newrun_int)

# once the range is suitable
if range_decision == "yes" and commands_decision == 'yes':

    runs_good = 'no'

    # do the next four runs (and then check)
    while runs_good == 'no':

        # if more than one set of priors was tested, get the correct set
        # and ask for a justification for using this set

        if (len(testprior_df) > 1):
            
            prior_row = getCorrectPriors(documentation, testprior_df, prior_type)
            
            # then get the correct range if uniform priors
            if prior_type == 'uniform':
                dist_range = [testprior_df.iat[prior_row, 0], testprior_df.iat[prior_row, 1]]

            # or the correct set of standard deviations for informative priors
            elif prior_type == 'informative':
                    for r in ML_means.index:
                        current_std = ML_means.loc[r, 'STD']
                        current_factor = testprior_df.loc[prior_row, r]
                        currentpriors_df.loc[r, 'STD'] = float(current_std) * float(current_factor)
            
        elif len(testprior_df) == 1:           
            documentation.add_paragraph()
            if prior_type == 'uniform': documentation.add_paragraph(' - so this range looks fine to use')
            elif prior_type == 'informative': documentation.add_paragraph(' - so these priors look fine to use')
            prior_row = 0
            
        # and get the correct additional commands
        correct_commands = testprior_df.loc[prior_row, 'Other Commands']
            
        documentation.add_paragraph("- I will now go ahead and do the next four runs, repeating the commands above each time")
        documentation.add_paragraph("- the run number, seed and codes for the resulting files are given below")
        documentation.add_paragraph(" - in each case, I will also make a log file which is suitable for Tracer, the code for which is also given in the table below")
        documentation.add_paragraph()

        print('Please wait while the remaining runs are generated.')

        # make start of table with first run values
        run_column = [1]
        allruns_column = [testprior_df.loc[prior_row, 'Run Number']]
        seed_column = [testprior_df.loc[prior_row, 'Seed']]
        orig_runcode = testprior_df.loc[prior_row, 'Run Code']
        run_log = orig_runcode + " - MCMC Log"
        run_sch = orig_runcode + " - MCMC Schedule"
        run_sto = orig_runcode + " - MCMC Stones"
        run_tra = orig_runcode + " - Log for Tracer"
        log_column = [run_log]
        sch_column = [run_sch]
        sto_column = [run_sto]
        tra_column = [run_tra]
        
        # and check if numerals need adding to run number
        try: 
            append = testprior_df.loc[prior_row, 'Run Number'].strip().split(' ', 1)[1] # if there is no suffix, this would throw an error
        except: 
            append = None
             
        
        # go through runs
        for r in range(2, 6):
            
            # add any necessary numerals to run number
            if append != None: current_run = str(r) + ' ' + append
            else: current_run = r

            # run Bayestraits
            new_seed = runBayestraits(bayestraits_folder, tree_file, traits_file, correct_commands, model_type, prior_type, documentation,
                                        exp_folder, current_run, tree_group, cutoff_type, dist_range, currentpriors_df, save_docs = False)

                    
            # add data to run table columns
            new_runcode = cutoff_type + " " + model_type.capitalize() + ' Model Run ' + str(current_run) + ' ' + datetime.now().strftime('%y%m%d')
            
            new_log = new_runcode + " - MCMC Log"
            new_sch = new_runcode + " - MCMC Schedule"
            new_sto = new_runcode + " - MCMC Stones"
            new_tra = new_runcode + " - Log for Tracer"
            
            run_column.append(r)
            allruns_column.append(current_run)
            seed_column.append(new_seed)
            log_column.append(new_log)
            sch_column.append(new_sch)
            sto_column.append(new_sto)
            tra_column.append(new_tra)

        # put together and print table
        runs_dict = {'Run':run_column, 'Seed':seed_column, 
                    'Log File':log_column, 'Schedule File':sch_column,
                    'Stones File':sto_column, "Log File for Tracer":tra_column, 'All Runs':allruns_column}
        runs_df = pd.DataFrame(runs_dict)
        addTableToDoc(runs_df.drop(columns='All Runs'), documentation, border_style = 'Table Grid')
        
    #===============================================================================================
    # STEP FIVE

        # print preamble
        documentation.add_paragraph()
        five_line = documentation.add_paragraph()
        five_line.add_run("5. Run diagnostics on all five independent runs, and repeat steps 3 & 4 with changed parameters if there is a problem with the analyses.").italic = True
        documentation.add_paragraph()
        documentation.add_paragraph("- I then went through the diagnostic plots with runs 2-5:")
        
        # check diagnostic plots
        plots_dict = {"Run":[2,3,4,5],
                    "ESS":4*["fine, lowest is  ( )"],
                    "Trace Plots":4*["all look "],
                    "Marginal Densities": 4*[""]} # TO-DO figure out how to make this work
        plots_df = pd.DataFrame(plots_dict)
        addTableToDoc(plots_df, documentation, border_style = 'Table Grid')
        documentation.add_paragraph()
        
        documentation.save(notes_filepath)

        input("Please input the correct data into the table in the document and press enter when done.")

        # USER ADDS INFORMATION INTO TABLE
        # reload document
        documentation = docx.Document(notes_filepath)
        
        # check if runs converge
        print('Please check the parameter means/variances, marginal densities and trace plots')
        runs_converge = input("Do the runs converge and mix well? yes/no\n")
        if runs_converge == 'yes':
            documentation.add_paragraph("- comparing independent runs shows:")
            documentation.add_paragraph("\t- the means and variances of all parameters are similar")
            documentation.add_paragraph("\t- the marginal densities for all runs are similar")
            documentation.add_paragraph("\t- the trace plots all look very similar")

        elif runs_converge == 'no':
            input('Please add explanation below the table in the document and press enter when done.')
            documentation = docx.Document(notes_filepath)
            
        # save the data from the previous runs
        if len(allruns_df) == 0: allruns_df = runs_df
        else: allruns_df = pd.concat([allruns_df, runs_df], ignore_index=True, sort=False)
            
        # and check if runs are good for user
        runs_good = input("Are you happy to go forward with these results? yes/no \n")

        # if yes, then just continue
        check_range = 'no'
        check_commands = 'no'

        # if no, offer the option to check a different set of priors
        # if 'skip' requested, then jump to redoing runs
        if runs_good == 'no':
            check_range = input('Would you like to check a different set of priors? yes/no/skip\n')
            while (check_range != 'yes') and (check_range != 'no') and (check_range != 'skip'):
                    check_range = input('Would you like to check a different set of priors? yes/no\n')    
            
            check_commands = input('Would you like to check a different set of additional commands? yes/no/skip\n')
            while (check_commands != 'yes') and (check_commands != 'no') and (check_commands != 'skip'):
                    check_commands = input('Would you like to check a different set of additional commands? yes/no\n')   
            
            if check_range == 'no': range_decision = 'yes'
            elif check_range == 'yes': range_decision = 'no'
            
            if check_commands == 'no': commands_decision = 'yes'
            elif check_commands == 'yes': commands_decision = 'no'  
            
            # also change to manual choice of final set of runs, to make sure correct set is chosen
            check_runset = True 
            
        # and do so if requested
        if check_range == 'yes' or check_commands == 'yes':

            while range_decision == "no" or commands_decision == 'no':
                    
                
                # if the priors are not suitable, get new priors
                if range_decision == 'no':
                    if prior_type == 'uniform':
                        testprior_df = getNewPriors(documentation, prior_type, testprior_df)
                        new_dist = [testprior_df.loc[testprior_df.index[-1], 'Minimums'], testprior_df.loc[testprior_df.index[-1], 'Maximums']]
                        currentpriors_df = None
                
                    elif prior_type == 'informative':
                        testprior_df = getNewPriors(documentation, prior_type, testprior_df, origpriors_df=ML_means)
                        new_dist = None
                    
                # if a previous set of priors are suitable, get the right set of priors
                else:
                    
                    # if the commands are also suitable, get the combination 
                    if commands_decision == 'yes':
                        prior_row = getCorrectPriors(documentation, testprior_df, prior_type)
                    
                    # otherwise just get the priors
                    if commands_decision == 'no':
                        prior_row = getCorrectPriors(documentation, testprior_df, prior_type, get_commands=False, first_run=True)
                        
                        # and add a new row for the new commands, with the correct priors in it
                        if prior_type == 'uniform': 
                            
                            repeatrange_df = pd.DataFrame({'Minimums':testprior_df.loc[prior_row, 'Minimums'], 'Maximums':testprior_df.loc[prior_row, 'Maximums'], 'Run Number':'n/a', 'Seed':0, 'Run Code':'n/a'}, index=[0])
                            testprior_df = pd.concat([testprior_df, repeatrange_df], ignore_index=True, sort=False)
                            
                            
                        elif prior_type == 'informative':
                            
                            new_index = len(testprior_df)
                            
                            new_row = pd.DataFrame(testprior_df[prior_row:(prior_row+1)].values, index=[new_index], columns=testprior_df.columns)
                            testprior_df = pd.concat([testprior_df, new_row], ignore_index=True, sort=False)
                            
                            # remove extraneous information from row
                            testprior_df.loc[testprior_df.index[-1], 'Seed'] = 'n/a'
                            testprior_df.loc[testprior_df.index[-1], 'Run Code'] = 'n/a'
                            testprior_df.loc[testprior_df.index[-1], 'Run Number'] = 'n/a'
                            testprior_df.at[testprior_df.index[-1], 'Other Commands'] = []

                            new_dist = None
                    
                    # then get the correct range of uniform priors
                    if prior_type == 'uniform':
                        dist_range = [testprior_df.iat[prior_row, 0], testprior_df.iat[prior_row, 1]]                        

                    # or the correct set of standard deviations for informative priors
                    elif prior_type == 'informative':
                            for r in ML_means.index:
                                current_std = ML_means.loc[r, 'STD']
                                current_factor = testprior_df.loc[prior_row, r]
                                currentpriors_df.loc[r, 'STD'] = float(current_std) * float(current_factor)

                # if the additional commmands are not suitable
                if commands_decision == 'no':
                    # get new additional commands
                    other_commands = getOtherCommands(testprior_df.at[testprior_df.index[-1], 'Other Commands'], documentation)
                
                # if previous commands are suitable, choose the correct ones
                elif commands_decision == 'yes' and range_decision == 'no':    
                     command_row = getCorrectPriors(documentation, testprior_df, prior_type, get_priors=False, first_run=True)
                     other_commands = testprior_df.loc[command_row, 'Other Commands']
    
                documentation.add_paragraph()
                documentation.add_paragraph("- I then redid the run by inputting the following:")
                    
                # rerun first run of Bayestraits 
                print('Please wait while the new run is generated')
                first_seed = runBayestraits(bayestraits_folder, tree_file, traits_file, other_commands, model_type, prior_type, documentation,
                                            exp_folder, run_num, tree_group, cutoff_type, new_dist, currentpriors_df, save_docs = True)
            
                # get new run code
                run_code = cutoff_type + " " + model_type.capitalize() + ' Model Run ' + str(run_num) + ' ' + datetime.now().strftime('%y%m%d')
        
                # add new information into row
                testprior_df.loc[testprior_df.index[-1], 'Seed'] = first_seed
                testprior_df.loc[testprior_df.index[-1], 'Run Code'] = run_code
                testprior_df.loc[testprior_df.index[-1], 'Run Number'] = run_num
                testprior_df.at[testprior_df.index[-1], 'Other Commands'] = other_commands
                
                # go through diagnostics
                checkDiagnostics(documentation, run_code, doc_file=notes_filepath)
                documentation = docx.Document(notes_filepath) 
        
                # decide on range type
                range_decision = input("Have you found a suitable set of priors? yes/no\n")
                while (range_decision != 'yes') and (range_decision != 'no'):
                    range_decision = input("Have you found a suitable set of priors? yes/no\n")  

                commands_decision = input('Have you found a suitable set of commands? yes/no\n')
                while (commands_decision != 'yes') and (commands_decision != 'no'):
                    commands_decision = input("Have you found a suitable set of commands? yes/no\n")
                
                # update run number to next roman numeral
                run_base, run_roman = run_num.strip().split(' ')
                newrun_int = roman_to_int(run_roman) + 1
                run_num = run_base + ' ' + int_to_roman(newrun_int)

        # check if another set of runs need to be done
        if (check_range == 'yes') or (check_commands == 'yes') or (check_commands == 'skip') or (check_range == 'skip'):
            
            redo_runs = input('Would you like to redo the remaining four runs? yes/no\n')
            while (redo_runs != 'yes') and (redo_runs != 'no'):
                    check_range = input('Would you like to redo the remaining four runs? yes/no\n')    
            
            # if not, then add an explanation into the document
            if redo_runs == 'no':
                
                if len(testprior_df) > 1:
                    print('Please explain which set of priors you want to use and why.')
                    prior_just = input(' - ')
                    documentation.add_paragraph(' - ' + prior_just)
                
                    # if there are multiple additional commands, justify which one is used
                    finish_loop = False
                    for p in range(0, len(testprior_df['Other Commands'])):
                        for q in range(p, len(testprior_df['Other Commands'])):
                            
                            # if two of the lists in the table are not equal:            
                            if testprior_df.at[p, 'Other Commands'] != testprior_df.at[q, 'Other Commands'] and finish_loop == False:        

                                print('Please explain which set of commands you want to use and why.')
                                command_just = input(' - ')
                                documentation.add_paragraph(' - ' + command_just)
                                finish_loop = True
                
                # and move on to step six
                runs_good = 'yes'
            
            # if yes, then note for later
            # and 
            elif redo_runs == 'yes':
                check_runset = True
            # then loop around again so a different set of four runs can be carried out

# record that everything now looks fine
documentation.add_paragraph()
documentation.add_paragraph(" - therefore, there is no evidence that the runs are not mixing well and converging on the same results, so I will go ahead and calculate the average log marginal likelihood without changing any more parameters\n")
        
#===============================================================================================
  # STEP SIX
        
# add preamble        
six_line = documentation.add_paragraph()
six_line.add_run("6. Once the diagnostics look good, calculate the average log marginal likelihood for the " + model_type + " model.\n").italic = True
        
documentation.add_paragraph("- the log marginal likelihood for each run is:")
        
lml_values = []

# if necessary, check which set of runs to use
if check_runset:
    
    print('Please choose the set of priors and commands to calculate the LMLs for.')
    
    # get the right set of priors
    prior_row = getCorrectPriors(documentation, testprior_df, prior_type, silent=True)
    
    final_list= []
    
    # and go through the list of runs to find the ones with the same ending
    # note that the original without an addition will throw an error
    correct_runnum = testprior_df.loc[prior_row, 'Run Number']
    try: correct_suffix = correct_runnum.strip().split(' ', 1)[1]
    except: correct_suffix = 'n/a'
    
    # go through all runs and find the correct rows
    for a in allruns_df.index:
        
        try: current_suffix = allruns_df.loc[a, 'All Runs'].strip().split(' ', 1)[1]
        except: current_suffix = 'n/a'
    
        if current_suffix == correct_suffix:
            final_list.append(a)
    
    # then filter by those rows
    finalruns_df = allruns_df.filter(final_list, axis=0)
    finalruns_df.reset_index(inplace=True)

else: finalruns_df = runs_df

# find log marginal likelihoods
for p in range(0, len(finalruns_df)):
    current_lml = "%.6f" % getLogMarginalLikelihoods(finalruns_df.at[p, 'Stones File'], exp_folder)
    lml_values.append(float(current_lml))

lml_dict = {'Run':[1,2,3,4,5],
                    'Log Marginal Likelihood':lml_values}
lml_df = pd.DataFrame(lml_dict)

# calculate average and standard deviation
average_lml = np.average(lml_df['Log Marginal Likelihood'])
std_lml = "%.3f" % round(np.std(lml_df['Log Marginal Likelihood']), 3)


# convert LMLs to strings with any trailing zeros
lml_df = lml_df.astype(object)
for l in lml_df.index:
    lml_df.loc[l, 'Log Marginal Likelihood'] = "%.6f" % lml_df.loc[l, 'Log Marginal Likelihood']
addTableToDoc(lml_df, documentation, border_style = 'Table Grid')

documentation.add_paragraph()
documentation.add_paragraph('- the average log marginal likelihood is ' + str(average_lml) + ', with a standard deviation of ' + str(std_lml))

#===============================================================================================
# save documentation

documentation.save(notes_filepath)
