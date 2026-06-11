# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

NOTE: PyYAML version 6.0.0 is not compatible with Python 3.13. An earlier version of Python was originally used to run this program;
    alternatively, PyYAML 6.0.3 is compatible with Python 3.13 and will work fine.

Takes as input:
    - Nexus & YAML file containing the set of trees downloaded from BirdTree
    - a folder to put the output file
To change inputs, see USER INPUTS section.

Then:
    - imports the NEXUS and YAML files
    - adds a 'Translate' section before the tree with all the species in it, and converts all the names in
        the tree to the appropriate numbers

Outputs:
    - a Nexus file containing the consensus tree in a format readable by BayesTraits

"""

# IMPORTS

import yaml
import pandas as pd
import os

#----------------------------------------------------------------
# USER INPUTS

# filepath of Nexus file from birdtree.org
original_nexus = r''
# and filepath of the corresponding YAML file
original_yaml = r''

# filepath of folder to put output file
output_folder = r''

#----------------------------------------------------------------
# ASSIGN NUMBERS TO EACH SPECIES

# import species names from YAML file
# and add to dataframe
names = [] 

with open(original_yaml) as y:
    dict = yaml.load(y, Loader=yaml.FullLoader)

translations_dict = {'Translations':list(range(1, len(dict['names'])+1)), 'Names':dict['names']}
translations_df = pd.DataFrame(translations_dict)

#----------------------------------------------------------------
# IMPORT NEXUS FILE
# by reading it in line by line

old_nexus = open(original_nexus, 'r')
old_nexustxt = old_nexus.readlines()
new_nexustxt = []
tree_txt = []

# find the 'begin trees' line (case-insensitive comparison)
for o in range(0, len(old_nexustxt)):
    
    if old_nexustxt[o].casefold() == 'BEGIN TREES;\n'.casefold():
        magic_number = o
        break

# copy everything up to and including the 'begin trees' line into the new file
new_nexustxt = old_nexustxt[0:o+1]
# and everything after that point into a temporary list
tree_txt = old_nexustxt[o+1:]
   
# then add in the translate command
new_nexustxt.append('\ttranslate\n')

# now, add in the translations from the table that was previously made
for t in range(0, len(translations_df) - 1):
    translation_line = '\t\t' + str(translations_df.loc[t, 'Translations']) + ' ' + translations_df.loc[t, 'Names'] + ',\n'
    new_nexustxt.append(translation_line)

# and add the final line separately b/c it needs to end in a semicolon
final_tline = '\t\t' + str(translations_df.loc[len(translations_df)-1, 'Translations']) + ' ' + translations_df.loc[len(translations_df)-1, 'Names'] + ';\n'
new_nexustxt.append(final_tline)

# then go through the remaining lines (ie the trees)
# identify the lines that are trees, and swap out any examples of the line for the annotation
for tree in tree_txt:
    
    if (tree.casefold()).startswith('\tTREE'.casefold()) or (tree.casefold()).startswith('\t\tTREE'.casefold()):
        new_tree = tree
        
        for u in range(0, len(translations_df)):
            if translations_df.loc[u, 'Names'] in tree:
                new_tree = new_tree.replace(translations_df.loc[u, 'Names'], str(translations_df.loc[u, 'Translations']))
        # and add an extra tab if necessary
        if (new_tree.casefold()).startswith('\tTREE'.casefold()):
            new_tree = '\t' + new_tree
    
    else: new_tree = tree
    new_nexustxt.append(new_tree)

#----------------------------------------------------------------
# FINALLY, EXPORT NEXUS FILE
# giving it a name of the author's choosing

#ask for input for name of output file
new_name = ''
while new_name.strip().split('.')[-1] != 'nex':
    print('What would you like to call your output (must be a .nex file)?')
    new_name = input()
new_filepath = os.path.join(output_folder, new_name)

# create file containing final text
new_file = open(new_filepath, mode = 'w')
new_file.write(''.join(new_nexustxt))
new_file.close()


        







