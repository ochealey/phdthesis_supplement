# -*- coding: utf-8 -*-
"""
@author: Olivia Healey

Takes as input:
    - TREES file containing the consensus phylogeny
        NOTE: this file should only contain a single phylogenetic tree
        NOTE: only consensus phylogenetic trees produced using BayesTrees have been tested; other tree formats may not work
    - TXT, tab-delimited files containing the node mean probabilities for each reconstruction produced by Tracer
        These can be produced by importing the log file from a reconstruction (after removing the header) into Tracer (v1.7.2) and choosing 
            'File > Export Data Table'.
        NOTE: the filepaths and filenames are given in separate lists. The order of the two lists MUST match up, i.e. the first filepath must match
        the first filename, the second filepath the second filename etc. Alternatively, one filepath can be given that applies to ALL filenames.
    - TXT file containing the names of the tags for each node in the tree, and the species that are descendants of each node
        A file containing the commands passed to BayesTraits when producing the reconstruction is suitable for this.
        NOTE: the file is assumed to have one tag per line, each beginning with 'AddTag'. Additional lines will be ignored.
        NOTE: it is assumed that the tag names all have corresponding node names, e.g. Tag-01 -> Node01. Other formats will likely not work!
    - TXT file containing information on species traits
        NOTE: this is assumed to be the tab-delimited TXT file produced by the 'reconstruction_1' program that was passed to BayesTraits when
            running the reconstruction
        NOTE: this file should contain ALL and ONLY those species (or sequences etc) that make up the tree
    - optionally, XLSX file containing a list of names to convert the names of the tip nodes to
        The names of these nodes will always be shown in the tree. This could e.g. be used to convert the sample names to species names.
        NOTE: set filename as 'ignore' to ignore
    
    - location of the output file
    - a prefix to add to all file names, in addition to the date and the suffix
        NOTE: final tree file names will be of the format '<prefix> <date> - <tree shape> <number>'. <number> will be added to each tree 
            file sequentially to prevent trees of the same shape being overwritten. This will not carry over between runs of the program!
            The name of the data file, if requested, will be of the format '<prefix> <date> - Data Table'
    - a list of file extensions for the tree files
        Options are: 'pdf', 'svg' or 'png'
        NOTE: either one value must be given for each tree, OR one value for ALL trees. 
    - an option to produce a data table containing the P(1) values for each individual run, and mean P(1) across all runs
    - an option to include nodes that did not produce probabilities across all runs
        NOTE: if False, nodes with probabilities in some runs, but not others, will be treated as if no probability was found; if True,
            the mean probability will be calculated from the runs that produced a probability
    - optionally, a list of nodes to mark
        See below for the parameters used to mark nodes.
        NOTE: the ORIGINAL node names (i.e. those in the BayesTraits output) must be used, even if the names are to be changed
    - an option to provide the names of all nodes, both tips and internal nodes
        NOTE: either one value (True/False) must be given for each tree, OR one value for ALL trees. 
    - an option to provide the numerical probabilities for each internal node (where available), alongside the pie charts
        NOTE: P(1) will be given in each case
    
    - a list of tree shapes to produce
        Options are: 'rectangular', 'circular', 'semicircular' or 'angular' - for more information, see the ete3 package.
        NOTE: each tree will be saved in a separate file
        NOTE: a shape must be given for EACH tree, even if all trees are the same shape; this determines the total number of trees
            produced. All other lists of variables for the tree files MUST line up with this list, i.e. the first variable in those
            lists will be used to produce the first tree, the second variable the second tree etc.
    - if including 'angular' trees, the angle to start the tree at, and the number of degrees over which to draw it
        NOTE: only one option can be given for ALL angular trees
    - the diameter of the pie charts for unmarked nodes
    - the diameter of the pie charts for marked nodes
    - a list of HEX codes of colours (e.g. '#FFFFFF') to colour the pie chart for unmarked nodes
        NOTE: the FIRST value in the list is for P(1) and the SECOND value in the list for P(0)
        NOTE: other types of colour code may work, but have not been tested
    - a list of HEX codes of colours (e.g. '#FFFFFF') to colour the pie chart for marked nodes
        NOTE: the FIRST value in the list is for P(1) and the SECOND value in the list for P(0)
        NOTE: other types of colour code may work, but have not been tested
    - the width of the lines connecting nodes in the tree
    - HEX code of colour (e.g. '#FFFFFF') to use for the lines connecting nodes in the tree
        NOTE: other types of colour code may work, but have not been tested
    - the font size for the names of the tip nodes and, if requested, the names of the internal nodes and numerical probabilities

    - an option to silence warnings related to reading in the tree file
    - an option to silence warnings related to reading in the probability file
    - an option to silence warnings related to matching tags to nodes
    - an option to silence warnings about nodes lacking a mean probabity
    - an option to silence warnings about nodes having no probability (i.e. that the node could not be found)
    - an option to silence warnings about tip nodes lacking a new name
    
Then:
    - matches the nodes from BayesTraits to the internal nodes in the consensus tree
    - for each internal node, calculates the mean probability of P(1) across runs and, if requested, adds the mean probability an
        individual P(1) probabilities for each run to a data table
    - for each tip node, gets the trait value (0 or 1) from the file provided
    - for each node with a valid probability (or, for the tip nodes, trait value), adds a pie chart giving the probability of P(0) vs P(1),
        and (if requested) the numerical value for P(1), to the correct node in the tree
        - the pie charts of any marked nodes are displayed differently, according to the user inputs
    - if requested, changes the names of the tip nodes; if not, displays the original names
    - if requested, displays the names of the internal nodes
    - displays the tree(s) using the shape (and other parameters) requested
    
Output:
    - optionally, a CSV file with a table containing, for each node, the P(1) probabilities in each individual run and the mean P(1) 
        probability across runs
    - file(s) of the requested type(s) containing a consensus tree with the average probabilities from the ancestral state reconstructions
        given as pie charts at each node in the tree
        - internal node names and numerical P(1) probabilities are also given if requested

"""

#==============================================================================
# IMPORTS

from datetime import datetime
import ete3
import numpy as np
import os
import pandas as pd
import re
import sys

#==============================================================================
#==============================================================================
#==============================================================================
# USER INPUTS


# filepath (without filename) for TREES file containing consensus phylogeny
tree_folder = r''
# filename for TREES file containing consensus phylogeny
tree_file = ''

# list of filepaths (without filenames) for TXT, tab-delimited files containing the node mean probabilities for each reconstruction produced 
#   by Tracer
# may be a) one folder for each file OR b) one value (still in the list) for ALL files
prob_folder = [r'']
# list of filenames of TXT files containing the node mean probabilities for each reconstruction
# if multiple folders are given, the filenames MUST be in the same order!
prob_files = ['', 
              '']

# filepath (without filename) for TXT file containing the tags for each node in the tree
tag_folder = r''
# filename of TXT file containing the tags for each node
tag_file = ''

# filepath (without filename) for TXT file containing information on species traits that was passed to BayesTraits
traits_folder = r''
# filename of TXT file containing information on species traits that was passed to BayesTraits
traits_file = ''

# filepath (without filename) of XLSX file containing a list of names to change the names of the tip nodes to (optional)
nodes_folder = tag_folder
# filename of XLSX file containing a list of names to change the names of the tip nodes to (optional)
nodes_file = '' # put 'n/a' to ignore
# name of sheet in file containing names to change to (optional)
nodes_sheet = ''
# column containing the original node names (optional)
nodes_col = ''
# column containing the new names (optional)
names_col = ''

#------------------------------------------------------------------------------
# output parameters

# filepath of folder to put output file(s)
save_folder = r''
# prefix to add to file names; date and suffix will also be added
# ' - <tree shape> <number>' will be added to the tree files; ' - Data Table' will be added to the data table if requested
tree_basename = ''

# list of file extensions for the tree(s) - options are 'pdf', 'svg' or 'png'
# may be a) one file extension for each file OR b) one file extension (still in the list) for ALL files
tree_ext = ['', '']

# produce a CSV table of the P(1) values for each individual run, and the mean P(1) across runs? True/False
print_datatable = False

# include nodes that do not have a result across all runs? True/False
include_partialnodes = False

# list of names of nodes to mark, e.g. with different colours (optional)
# names MUST be the original node names
marked_nodes = ['', '']
# options to mark these nodes are in 'visualisation parameters' below

# give the names of ALL nodes (tip and internal)? True/False
# may be a) one value for each file OR b) one value (still in the list) for ALL files
show_nodenames = [False, False]

# give the numerical probabilities (in addition to pie charts) for each node? True/False
# may be a) one value for each file OR b) one value (still in the list) for ALL files
show_redprob = [False, False]
# the number of decimal places to round the numerical probabilities to
prob_dp = 4

#------------------------------------------------------------------------------
# visualisation parameters

# list of tree shapes to produce - options are 'rectangular', 'circular', 'semicircular' or 'angular'
# a shape must be given for EACH tree - the number of values in the list is the number of trees that are produced
tree_shape = ['', '']
# if including an angular tree, the angle to start the tree at (optional)
start_position = 0
# if including an angular tree, the degrees over which to draw the tree (optional)
tree_span = 0

# diameter of pie charts for unmarked nodes
pie_size = 0
# diameter of pie charts for marked nodes
markedpie_size = 0

# list of HEX codes of colours to use to draw the pie chart for unmarked nodes
# the FIRST value is for P(1) and the SECOND for P(0)
pie_colour = ['', '']
# list of HEX codes of colours to use to draw the pie chart for marked nodes
# the FIRST value is for P(1) and the SECOND for P(0)
markedpie_colour = ['', '']

# width of the lines connecting nodes in the tree
line_width = 0
# HEX code of colour to use for the lines connecting nodes in the tree
line_colour = '#'
# font size for node names and (if requested) numerical probabilities
font_size = 7

#------------------------------------------------------------------------------
# warning parameters

# silence warnings related to reading in the tree file? True/False
silence_treefile = False

# silence warnings related to reading in the probability file? True/False
silence_probfile = False

# silence warnings about matching tags with nodes? True/False
silence_assigntag = False

# silence warnings about nodes lacking a mean probability? True/False
silence_meanprob = False

# silence warnings about nodes having no probability (i.e. the node could not be found)? True/False
silence_noprob = False

# silence warnings about tip nodes lacking a new name? True/False
silence_noname = False

#==============================================================================
#==============================================================================
# DO CHECKS

# convert tree_shape to list if given as string (should not be)
if type(tree_shape) == str: tree_shape = [tree_shape]

# convert tree_shape to list if given as string (should not be)
if type(tree_ext) == str: tree_ext = [tree_ext]

# check number of tree file extensions is correct
if len(tree_ext) != 1 and len(tree_ext) != len(tree_shape):
    print('Error! The tree file extensions does not match the number of trees.')
    sys.exit()

# check number of node name designations is correct
if len(show_nodenames) != 1 and len(show_nodenames) != len(tree_shape):
    print('Error! The number of values given for whether to show names of nodes does not match the number of trees.')
    sys.exit()

# check number of red probability designations is correct
if len(show_redprob) != 1 and len(show_redprob) != len(tree_shape):
    print('Error! The number of values given for whether to show the red probability as a number does not match the number of trees.')
    sys.exit()

#==============================================================================
# READ IN TRAITS & NAMES FILES
traits_filepath = os.path.join(traits_folder, traits_file)
traits_df = pd.read_csv(traits_filepath, sep='\t', names=['Species', 'Trait'], index_col=0)

if nodes_file != 'n/a':
    nodes_filepath = os.path.join(nodes_folder, nodes_file)
    names_df = pd.read_excel(nodes_filepath, nodes_sheet, usecols=[nodes_col, names_col], index_col=nodes_col)

#==============================================================================
# READ IN TREE
# as Ete3 requires a Newick tree, I will have to pull out the Newick tree
# in the BayesTree NEXUS file and then translate each node in the tree to provide the correct name

# read in tree file
tree_filepath = os.path.join(tree_folder, tree_file)
with open(tree_filepath, 'r') as file:
    nexus_tree = file.readlines()

# go through tree file
translate_line = ''
tree_line = ''

for line in range(0, len(nexus_tree)):

    # find translate section
    if nexus_tree[line] == '\ttranslate\n':
        translate_line = line
    
    # find tree
    if nexus_tree[line].startswith('\t\ttree'):
        tree_line = line

# if the translate or tree lines were not found, throw an error
if not silence_treefile:
    if translate_line == '':
        print('Error! Could not find the translate section of the file!')
        sys.exit()
    elif tree_line == '':
        print('Error! Could not find the tree in the file!')
        sys.exit()

# read in the tree
full_tree_line = nexus_tree[tree_line]
newick_tree = full_tree_line.strip().split('= ')[1]
tree = ete3.Tree(newick_tree)

# read in the translation lines as dataframe
# assumes translation section ends immediately before trees, with no blank lines between (as found in BayesTree output)
sp_numbers = []
sp_names = []

for sp in range((translate_line+1), tree_line):
    
    current_species = nexus_tree[sp]
    
    # then split into species number and name
    # program appears to ignore tabs and new lines during this process
    species_number, species_name = current_species.strip().split('\t', 1)
    
    # remove final comma or semicolon from name
    species_name = species_name.strip().split(',')[0]
    species_name = species_name.strip().split(';')[0]
    
    # then add to dataframe lists
    sp_numbers.append(species_number)
    sp_names.append(species_name)

# create translation dataframe
translate_dict = {'Number':sp_numbers, 'Species':sp_names}
translate_df = pd.DataFrame(translate_dict)

# go through each node in the tree
# and convert its number to the correct name from the translation dataframe
for leaf in tree.get_leaves():
    
    leaf_number = leaf.name
    leaf_found = False
    
    # find the corresponding number in the translation dataframe
    for t in range(0, len(translate_df)):
        if translate_df.loc[t, 'Number'] == leaf_number:
            leaf.name = translate_df.loc[t, 'Species']
            leaf_found = True
            break
    
    # print warning if leaf not found
    if leaf_found == False and (not silence_treefile): print('Error! Could not find name of species with number ' + leaf_number + '!')
    
#==============================================================================
# READ IN TREE PROBABILITIES AND TAG SPECIES
# and combine into dataframe

# find paths for probability data tables

# first check that folder is a valid length
if type(prob_folder) != str and len(prob_folder) != 1 and len(prob_files) != len(prob_folder) and (not silence_probfile):
    print('Error! The number of folders given for the probability data tables does not match the number of files.')
    sys.exit()

# either get the file paths from the file codes
# or join together prob_files and one or more prob_folders
prob_paths = []
for p in range(0, len(prob_files)):
    
    
    # get the correct folder
    if type(prob_folder) == str: current_folder = prob_folder
    elif len(prob_folder) == 1: current_folder = prob_folder[0]
    else: current_folder = prob_folder[p]

    prob_paths.append(os.path.join(current_folder, prob_files[p]))
        
# create empty dataframe to add into all nodes and probabilities
node_dict = {}
node_df = pd.DataFrame(node_dict)

# go through each table to get the mean probabilities
for r in range(0, len(prob_paths)):
    prob_filepath = prob_paths[r]
    current_probdf = pd.read_csv(prob_filepath, sep='\t', index_col='Summary Statistic')
    
    for q in current_probdf.columns:
        
        current_average = current_probdf.loc['mean | mode', q]
        current_median = current_probdf.loc['median', q]
        
        # remove any columns that do not contain a probability of state 1
        # (as probabilities of state 0 are just 100 - P(1))
        if not q.endswith('P(1)'):
            current_probdf.drop(q, axis=1, inplace=True)
        
        # and remove any mode probabilities (median = 'n/a' in those cases)
        elif pd.isna(current_median) and current_average != '--':
            current_probdf.loc['mean | mode', q] = '--'
        
        # rename remaining columns to remove the P(1)
        current_probdf = current_probdf.rename(columns={q:q.replace(' P(1)', '')})
    
    # add means column to node dataframe
    col_name = 'P(1) Run ' + str(r+1)
    node_df[col_name] = current_probdf.loc['mean | mode']

# go through table and get mean for all runs
all_means = []
for n in node_df.index:
    
    valid_result = True
    current_values = []
    
    for o in node_df.columns:
        
        # if nodes found in only some runs are valid, then save all values as numbers
        if include_partialnodes and node_df.loc[n, o] != '--':
            current_values.append(float(node_df.loc[n, o]))
        
        # otherwise, if there is a (previously not found) invalid result, then do not give a valid mean
        elif valid_result == True and include_partialnodes == False: 
            if node_df.loc[n, o] == '--':
                all_means.append('n/a')
                valid_result = False
            
            # otherwise save the value as a number
            else: current_values.append(float(node_df.loc[n, o]))

    if valid_result == True:
        if len(current_values) == 0:
            all_means.append('n/a')
        else:
            current_mean = np.average(current_values)
            all_means.append(current_mean)

node_df['Mean P(1)'] = all_means

# add in species column
node_df['Species'] = 'n/a'

# read in tag information
tag_filepath = os.path.join(tag_folder, tag_file)
with open(tag_filepath, 'r') as file:
    tag_lines = file.readlines()

# go through tags and add the species include in the tag to the dataframe
for t in tag_lines:
    
    tag_assigned = False
    
    if t.startswith('AddTag '):
        
        current_line = t.replace('AddTag ', '')
        current_tag, tag_species = current_line.strip().split(' ', 1)
        
        # get species as list and sort into alphabetical order
        tag_splist = tag_species.strip().split()
        tag_splist = sorted(tag_splist)
        
        # find correct node in dataframe
        for node in node_df.index:
            
            if node.replace('Node', '') == current_tag.replace('Tag-', ''):
                
                node_df.at[node, 'Species'] = tag_splist
                tag_assigned = True
        
        # throw warning if tag not found
        if tag_assigned == False and (not silence_assigntag):
            print('Error! ' + current_tag + ' could not be assigned to a node in the tree')

# and add in the root species based on the species in the traits folder
node_df.at['Root', 'Species'] = sorted(traits_df.index)

#==============================================================================
# ASSIGN BAYESTRAIT NODES TO TREE NODES
# AND TAG WITH PROBABILITIES
# THEN CREATE PIE CHART
# AND CHANGE END NODES (if necessary)

tree_nodes = []

# set styles for main nodes, red/not red end nodes & empty nodes
main_style = ete3.NodeStyle()
main_style['size'] = 0.01
main_style['fgcolor'] = 'black'
main_style['hz_line_width'] = line_width
main_style['vt_line_width'] = line_width
main_style['hz_line_color'] = line_colour
main_style['vt_line_color'] = line_colour

p1_style = ete3.NodeStyle()
p1_style['hz_line_width'] = line_width
p1_style['vt_line_width'] = line_width
p1_style['hz_line_color'] = line_colour
p1_style['vt_line_color'] = line_colour
p1_style["fgcolor"] = pie_colour[0]
p1_style['size'] = pie_size*0.9

p0_style = ete3.NodeStyle()
p0_style['hz_line_width'] = line_width
p0_style['vt_line_width'] = line_width
p0_style['hz_line_color'] = line_colour
p0_style['vt_line_color'] = line_colour
p0_style["fgcolor"] = pie_colour[1]
p0_style['size'] = pie_size

# go through every node
for x in tree.traverse('levelorder'):    

    # and change the width of the lines    
    x.img_style = main_style
    
    # if one of the final nodes, get the information from the traits dataframe
    if x.is_leaf():
        
        for tr in traits_df.index:
            
            # find the right species
            if tr == x.name:

                # get trait presence or absence                 
                # and change node to 
                
                if traits_df.loc[tr, 'Trait'] == 1:
                    x.set_style(p1_style)
                elif traits_df.loc[tr, 'Trait'] == 0:
                    x.set_style(p0_style)

        # and then change the names of the end nodes if given
        if nodes_file != 'n/a':
            
            name_found = False
            for sp in names_df.index:
                
                if x.name == sp:
                    
                    x.name = ' ' + names_df.loc[sp, names_col] # space added to give a bit of distance from end of branch
                    name_found = True

            if not name_found and not silence_noname:
                print('Warning! Name for ' + x.name + ' not found!')

        # and add name with correct font size & italics
        N = ete3.AttrFace('name', fsize=font_size, fstyle='italic')    
        x.add_face(N, 0, position='branch-right')

    # otherwise, if it is an internal node, find the ancestral probability
    elif not x.is_leaf():    

        # and get every descendent of that node that is a species
        node_descs = []
        for desc in x.traverse():            
            if desc.is_leaf():
                node_descs.append(desc.name)
        
        # sort the descendents alphabetically - this should produce the same list as in 'species'
        node_descs = sorted(node_descs)
        
        node_found = False
        # and go through the dataframe to find the appropriate node
        for y in node_df.index:
            
            if node_df.loc[y, 'Species'] == node_descs:
                node_found = True
                x.name = y
                                
                # then add pie chart to node
                # unless there is no valid result
                try:
                    red_probability = float(node_df.loc[y, 'Mean P(1)'])
                    red_chance = red_probability*100
                    red_percents = [red_chance, (100-red_chance)]
                    
                    # check if node is marked and add appropriate pie chart
                    if y in marked_nodes:
                        red_piechart = ete3.faces.PieChartFace(red_percents, width=markedpie_size, height=markedpie_size, colors=markedpie_colour)
                    else:
                        red_piechart = ete3.faces.PieChartFace(red_percents, width=pie_size, height=pie_size, colors=pie_colour)
                
                    x.add_face(red_piechart, column=0)
                    
                    x.add_feature('red_prob', round(red_probability, prob_dp))
                    
                except: 
                    
                    # remove default node appearance (small blue dot)
                    
                    
                    if (not silence_meanprob):
                        print('Warning! ' + y + ' does not have a mean probability.')
        
                # add node to list of those in tree
                tree_nodes.append(y)
        
        if node_found == False and (not silence_noprob): 
            print('Error! Could not find node for tree node ' + x.name + '!' )

# determine whether trees need to be produced that show the node names, red probabilities, or both
tree_both = False
tree_names = False
tree_probs = False

if True in show_nodenames and True in show_redprob:
        
    # check which types of tree need to be checked
    if len(show_nodenames) == 1 and len(show_redprob) == 1: tree_both = True
    
    elif len(show_nodenames) == 1:
        tree_both = True
        if False in show_redprob:
            tree_names = True
    
    elif len(show_redprob) == 1:
        tree_both = True
        if False in show_nodenames:
            tree_probs = True
    
    elif len(show_nodenames) > 1 and len(show_redprob) > 1:
        for s in range(0, len(show_nodenames)):
            
            if show_nodenames[s] and show_redprob[s]:
                tree_both = True
            elif show_nodenames[s]:
                tree_names = True
            elif show_redprob[s]:
                tree_probs = True

# if only node names need to be shown, produce a tree showing node_names
elif True in show_nodenames: tree_names = True
    
# if only numerical probabilities need to be shown, produce a tree showing the red probabilities
elif True in show_redprob: tree_probs = True

# then create trees

# add names to node
if tree_both or tree_names:    
    named_tree = tree.copy()
    
    # add node names to nodes
    for m in named_tree.traverse():
            
        if not m.is_leaf():
            m.add_face(ete3.TextFace(m.name, fsize=font_size), column=1, position = "branch-right")    

# add probs to (separate) tree
if tree_probs:

    prob_tree = tree.copy()    

    for n in prob_tree.traverse():
        
        if not n.is_leaf():
            
            # add probability if present
            if hasattr(n, 'red_prob'):
                n.add_face(ete3.TextFace(n.red_prob, fsize=font_size), column=1, position="branch-right")
    
# add combination of names & probs if required
if tree_both:
    
    combo_tree = named_tree.copy()
    
    # add probabilities to nodes
    for n in combo_tree.traverse():
        
        if not n.is_leaf():
            
            # add probability if present
            if hasattr(n, 'red_prob'):
                n.add_face(ete3.TextFace(n.red_prob, fsize=font_size), column=1, position="branch-right")

#==============================================================================
# STYLE WHOLE TREE

for shape in range(0, len(tree_shape)):
    final_style= ete3.TreeStyle()
    final_style.show_leaf_name = False # prevent names shown twice
    final_style.show_scale = False # remove scale
    
    # make correct shape
    if tree_shape[shape] == 'rectangular':
        final_style.mode = 'r'
    elif tree_shape[shape] == 'circular':
        final_style.mode = 'c'
    elif tree_shape[shape] == 'semicircular':    
        final_style.mode = 'c'
        final_style.arc_start = -180
        final_style.arc_span = 180
    elif tree_shape[shape] == 'angular':
        final_style.mode = 'c'
        final_style.arc_start = start_position
        final_style.arc_span = tree_span
    
    
    # determine which tree is being used
    # (ie if node names or numerical probabilities are being included)
    
    if len(show_nodenames) == 1: current_nodenames = show_nodenames[0]
    else: current_nodenames = show_nodenames[shape]
    
    if len(show_redprob) == 1: current_redprob = show_redprob[0]
    else: current_redprob = show_redprob[shape]
    
    if current_nodenames and current_redprob: current_tree = combo_tree.copy()
    elif current_nodenames: current_tree = named_tree.copy()
    elif current_redprob: current_tree = prob_tree.copy()
    else: current_tree = tree.copy()

    #==============================================================================
    # SAVE TREE
    # add a distinguishing end name if more than one tree or the data table is being generated
    # and a letter to the base ID
    if len(tree_ext) == 1: current_ext = tree_ext[0]
    else: current_ext = tree_ext[shape]
    
    if len(tree_shape) > 1 or print_datatable:
        
        shape_letter = 1 + shape
        
        final_treename =  tree_basename + ' ' + datetime.now().strftime('%y%m%d') + ' - ' + tree_shape[shape].capitalize() + ' ' + str(shape_letter) + '.' + current_ext
    else: 
        final_treename =  tree_basename + ' ' + datetime.now().strftime('%y%m%d') + '.' + current_ext
    
    save_filepath = os.path.join(save_folder, final_treename)
    current_tree.render(save_filepath, tree_style=final_style)

#==============================================================================
# SAVE DATA TABLE
# if requested

if print_datatable:
    
    # drop species column
    datatable = node_df.drop('Species', axis='columns')

    # get only those species found in tree
    for d in datatable.index:
        if not (d in tree_nodes):
            datatable.drop(d, axis='rows', inplace=True)

    datatable_name = tree_basename + ' - Data Table.csv'
    datatable.to_csv(os.path.join(save_folder, datatable_name))

