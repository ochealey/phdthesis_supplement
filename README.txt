1. INTRODUCTION

This repository contains code produced for chapter 4 of my thesis - see that work for more details on the context, and the specific packages used. Information on each specific program can also be found in its header.

Below is a brief explanation of how to implement the procedures discussed in that chapter. BayesTraits (version 4.0.0; https://www.evolution.reading.ac.uk/BayesTraitsV4.0.0/BayesTraitsV4.0.0.html) and Tracer (version 1.7.2; https://beast.community/tracer) are also used.

2. SCORING SPECIES FOR BAYESTRAITS

To produce a list of species and an associated trait (e.g. presence of ketocarotenoid-based red colouration) suitable for the Multistate model in BayesTraits, use the 'reconstruction_1' program. This program takes a list of species and the values for a trait, and produces a file suitable for BayesTraits.

3. PRODUCING TREE FOR BAYESTRAITS

For this chapter, the phylogenetic tree provided was already of a suitable format, so there are no additional programs for tree conversion. The 'tree' programs produced for chapter 2 (chapter_2, section 5 of the README file) can be used to download a phylogenetic tree from  BirdTree (https://birdtree.org/) and convert it to a suitable format for BayesTraits.

4. CARRYING OUT ANCESTRAL STATE RECONSTRUCTION IN BAYESTRAITS

To choose the priors for the ancestral state reconstruction based on a maximum likelihood analysis, use the 'reconstruction_2' programs. The maximum likelihood analysis must be produced separately, using BayesTraits before choosing the priors - see the BayesTraits manual for more information on how to do this. There are two types of priors: noninformative (uniform) or informative priors.

For noninformative priors:
- reconstruction_2a calculates the minimum and maximum values for each prior in the maximum likelihood analysis. This can then be used to inform a range to use across all priors.

For informative priors:
- reconstruction_2b calculates the mean value for each prior in the maximum likelihood analysis, and the standard deviation as 025x the mean. These values can then be used as the informative priors.

The ancestral state reconstruction must then be run separately, in command-line BayesTraits - see the BayesTraits manual for more information on how to do this. It is recommended, if displaying the tree (section 5), to save the BayesTraits input commands to a file.

After running the ancestral state reconstruction:

- reconstruction_3 renames and moves the files produced by BayesTraits, and creates an amended version of the log file that can be read by Tracer
- reconstruction_4 extracts the log marginal likelihoods from a set of stones files, and returns them, their average, and their standard deviation. This is not required for the reconstruction itself, but can be useful if comparing different models.

5. DISPLAYING THE ANCESTRAL STATE RECONSTRUCTION

To display the ancestral state reconstruction as a phylogenetic tree, use 'display_1'. This program takes a consensus phylogeny and adds the probabilities of the presence and absence of the trait at each node, based on the ancestral state reconstruction run in BayesTraits. The probabilities are given as pie charts, with various options to add additional information and style the phylogenetic tree.
