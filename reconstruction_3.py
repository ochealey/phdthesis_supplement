# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - a folder containing the files produced by a BayesTraits run (of a Discrete or Multistate model)
        NOTE: this is the same folder that BayesTraits is in
    - TXT file containing information on species traits that was passed to BayesTraits for the run
        NOTE: this is the file that the output files should be named after
    - the run number
        It is assumed that multiple repeats will be run of the same model with the same starting conditions; this value can be used to denote 
            which of those repeats this run is.
        NOTE: any value that can be converted by the program to text can be used here. Numbers and text have been explicitly tested.
    - a prefix to add to all file names, in addition to the run number & date, and the suffix denoting file type
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - finds the log, schedule and stones files produced by BayesTraits during the run
        NOTE: the program will not continue if all three files are not found
    - creates a Tracer-readabe version of the log file by stripping out the front matter
    - renames the files in the format '<prefix> Run <run number> <date> <suffix>, with the suffixes as follows:
        - ' - MCMC Log' for the log file
        - ' - MCMC Schedule' for the schedule file
        - ' - MCMC Stones' for the stones file
        - ' - Log for Tracer' for the amended log file suitable for Tracer
    - moves the files as requested

Outputs:
    - TXT BayesTraits output files, moved and renamed
    - an amended BayesTraits log file that can be read by Tracer, in TXT format
    
"""

import re

import os
import sys
from datetime import datetime
import shutil

#===============================================================================================

# USER INPUTS

# filepath of folder containing files produced by BayesTraits
source_folder = r''

# filename of TXT file containing information on species traits that was passed to BayesTraits
# this is the file that the output files should be named after
source_doc = ''

# the run number, i.e. the number of times the set of runs have (now) been repeated
# this can be a number or text
run_num = ''

# prefix to add to file names; run number, date and suffix denoting file type will also be added (optional)
# ' - MCMC Log' will be added to the log file, ' - MCMC Schedule' to the schedule file, ' - MCMC Stones' to the stones file and 'Log for
#   'Tracer' to the (new) file suitable for Tracer
base_title = ''

# filepath of folder to put output files
dest_folder = r''

#===============================================================================================
# FIND DOCUMENTS
log_name = source_doc + '.Log.txt'
schedule_name = source_doc + '.Schedule.txt'
stones_name = source_doc + '.Stones.txt'

log_path = 'n/a'
schedule_path = 'n/a'
stones_path = 'n/a'

for root, dirs, files in os.walk(source_folder):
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
todays_date = datetime.now().strftime('%Y%m%d')[2:]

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









