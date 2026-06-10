# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - TRE file containing a consensus phylogenetic tree as produced by SumTress (from a set of BirdTree trees)
    - the location & name of a temporary file
        This file will be deleted when the program ends.
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - imports the TRE file and removes any unnecessary blank lines
    - adds a 'Translate' section to the file listing all the species, and translates all the names in the tree to numbers

Outputs:
    - a TRE file containing the consensus phylogenetic tree in a format readable by BayesTraits

"""

# IMPORTS

import pandas as pd
import os

#----------------------------------------------------------------
# USER INPUTS

# input TRE file from sumtrees output
original_tre = r''

# filepath for file to temporarily save tree to - will be deleted after program has run
temp_file_name = r''

# filepath of folder to put output file
output_folder = r''

#----------------------------------------------------------------
# IMPORT TRE FILE
# by reading it in line by line

old_tre = open(original_tre, 'rb')
firstold_tretxt = old_tre.read()
decoded_txt = firstold_tretxt.decode("utf-16")
old_tre.close()

temp_file = open(temp_file_name, mode = 'w')
temp_file.write(decoded_txt)
temp_file.close()

temp_file = open(temp_file_name, 'r')
secondold_tretxt = temp_file.readlines()
temp_file.close()
os.remove(temp_file_name)

old_tretxt = []

# strip out all of the extra lines, as they are just getting in the way
for f in range(0, len(secondold_tretxt)):
   
    line = secondold_tretxt[f]

    if line == '\n' and (f == 0 or secondold_tretxt[f-1] == '\n') and (f >= (len(secondold_tretxt) - 1) or secondold_tretxt[f+1] == '\n'):
        old_tretxt.append(line)

    elif line != '\n':
        old_tretxt.append(line)

#----------------------------------------------------------------
# ASSIGN NUMBERS TO EACH SPECIES

magic_startnumber = 0
magic_endnumber = 0
begin_treenumber = 0
end_treenumber = 0

# find the taxon list in the TRE file
# by finding the 'TAXLABELS' line (case-insensitive comparison) and the end line
# also find the 'begin trees' line for later
for o in range(0, len(old_tretxt)):
    
    if old_tretxt[o].casefold() == 'BEGIN TAXA;\n'.casefold():
        magic_startnumber = o
    
    if old_tretxt[o].casefold() == 'BEGIN TREES;\n'.casefold():
        begin_treenumber = o
    
    if old_tretxt[o].casefold() == 'END;\n'.casefold() and o > begin_treenumber: #find end of trees (must come after beginning of trees)
        end_treenumber = o
    
    if old_tretxt[o].casefold() == '  ;\n'.casefold():
        magic_endnumber = o

# then create a dictionary of taxon names and their corresponding labels
# removing the whitespace from the name
taxon_names = []

for p in range(magic_startnumber+3, magic_endnumber):
    
    current_name = old_tretxt[p].lstrip().split('\n')[0]
    taxon_names.append(current_name)
    
translations_dict = {'Translations':list(range(1, len(taxon_names)+1)), 'Names':taxon_names}
translations_df = pd.DataFrame(translations_dict)

#----------------------------------------------------------------
# COPY NEXUS FILE
# add new beginning text to file
new_tretxt = ['#NEXUS\n', '\n', 'BEGIN TREES;\n', '\ttranslate\n']

for t in range(0, len(old_tretxt)):
    
    translation_name = 'n/a'
    translation_number = 'n/a'
        
    # then add numbers to the individual labels
    if magic_startnumber + 2 < t < magic_endnumber:
            
        # find correct number for this species
        for q in range(0, len(translations_df)):
            if translations_df.loc[q, 'Names'] == old_tretxt[t].lstrip().split('\n')[0]:
                translation_name = translations_df.loc[q, 'Names']
                translation_number = str(translations_df.loc[q, 'Translations'])
            
        # insert the translation number into the line and add a comma/semicolon
        if t == magic_endnumber - 1:
            new_line = '\t\t' + translation_number + ' ' + translation_name + ';\n'
        else: 
            new_line = '\t\t' + translation_number + ' ' + translation_name + ',\n'
        
        new_tretxt.append(new_line)

    # then go through the tree(s)
    # identify the lines that are trees, and swap out any examples of the line for the annotation
    elif begin_treenumber < t < end_treenumber:
        
        new_tree = '\t\t' + old_tretxt[t].lstrip()
        
        for u in range(0, len(translations_df)):
            
            species_name = translations_df.loc[u, 'Names']
            
            if species_name in old_tretxt[t]:
                new_tree = new_tree.replace(species_name, str(translations_df.loc[u, 'Translations']))
    
        new_tretxt.append(new_tree)
    
    # copy directly into the new text everything after the tree(s)
    elif t >= end_treenumber:
        new_tretxt.append(old_tretxt[t])    
    
    
#---------------------------------------------------------------- 
# FINALLY, EXPORT NEXUS FILE
# giving it a name of the author's choosing

#ask for input for name of output file
new_name = ''
while new_name.strip().split('.')[-1] != 'tre':
    print('What would you like to call your output (must be a .tre file)?')
    new_name = input()
new_filepath = os.path.join(output_folder, new_name)

# create file containing final text
new_file = open(new_filepath, mode = 'w')
new_file.write(''.join(new_tretxt))
new_file.close()


        







