1. INTRODUCTION

This repository contains code produced for chapter 2 of my thesis - see that work for more details on the context, and the specific packages used. Information on each specific program can also be found in its header.

Below is a brief explanation of how to implement the procedures discussed in that chapter. Note that most information is originally derived from reports produced by BLAST (https://blast.ncbi.nlm.nih.gov/Blast.cgi). Text reports were downloaded from BLAST for this purpose from December 2020--June 2021; other types or versions of reports have not been tested.

2. EXON PRESENCE

To generate a table of the presence of the exons searched for in a set of BLAST reports, use the 'exons' programs:

- exons_1a gives the exon presence as described in chapter 2 (missing, non-significant, present, multiple)
- exons_1b gives the exon presence as the lowest e-value for that exon

- exons_2 can be used to check if exon A is on the same strand as any other exon

3. DETERMINING INTRON LENGTHS

To generate a table of the lengths of all introns, use the 'all_lengths' programs:

- all_lengths_1a produces a list of all intron lengths as described in chapter 2 (section 2.3.4), including region C-1 but NOT including introns C-1A and 1A-1
- all_lengths_1b produces a list of all intron lengths as described in chapter 2 (section 2.3.4), including introns C-1A and 1A-1, but NOT including region C-1
- all_lengths_2 produces a set of summary calculations for the intron lengths, which was used to determine which intron to use as the negative control

To generate a list of the lengths of specific regions, use the 'lengths' programs:

- lengths_1 produces a list of lengths for a specific region between two exons

The lengths can then be N-adjusted as described in chapter 2, section 2.3.5: 

- lengths_2a retrieves a set of sequences for a region from Entrez, based on the BLAST report
- lengths_2b does the same, but manual instructions can be given

Note that these programs retrieve sequences from Entrez, so should be used in compliance with Entrez's policies on retrieving data.

- lengths_3 provides a list of unknown nucleotides from the retrieved sequences. Lengths will then have to be manually adjusted if desired.

4. SCORING SPECIES FOR BAYESTRAITS

To produce a list of species and associated traits (e.g. insertion presence) suitable for BayesTraits, use the 'scoring' programs. These programs require the list of intron lengths as produced in section 2.

There are two types of cutoff: region length and insertion length. This is described further in chapter 2, section 2.3.6.

For region length cutoffs:
- scoring_1a_i calculates the correct % boundary, e.g. the 90th percentile for the list of lengths it is given
- scoring_1a_ii produces a file suitable for BayesTraits based on a numerical cutoff, e.g. that calculated using scoring_1a

For insertion length cutoffs:
- scoring_1b produces a file suitable for BayesTraits based on the given insertion cutoff. A file with insertion lengths must also be provided for this.

This is the minimum required to produce a suitable file, but additional programs can be used:

- scoring_2 checks the species names against a reference list
- scoring_3 uses the file produced by scoring_1 (ie produced for BayesTraits) to calculate the number of species with an insertion for a given model's cutoff parameters

5. PRODUCING TREE FOR BAYESTRAITS

To use BirdTree (https://birdtree.org) to produce a phylogenetic tree for BayesTraits, use the 'tree' programs:

- tree_1a produces a list of species based on the file produced in section 4 (ie a tab-delimited TXT file). This list can then be copied and pasted into BirdTree to produce a phylogeny of those species.
- tree_1b produces a list of species based on a CSV file. This list can then be copied and pasted into BirdTree to produce a phylogeny of those species.
- tree_2 converts the tree from BirdTree into a format suitable for BayesTraits.

This is sufficient to produce the file for BayesTraits. Additionally, a consensus tree produced from the BirdTree set of trees using SumTrees can be converted into a format suitable for BayesTraits using tree_3. It is probably easier to just use BayesTrees for this after converting the whole set of trees, however.

6. USING BAYESTRAITS

To use the Discrete model in BayesTraits via Python, use 'processing_1' and follow the prompts. The program assumes that Microsoft Word is used to open the document when prompted; other word processors have not been tested. Note that the program has to be run separately for the independent & dependent models.

7. TL;DR

A. exon_1a OR exon_1b = exon presence (chapter 2, section 2.3.3)

B. all_lengths_1a OR all_lengths_1b = lengths of all introns (chapter 2, section 2.3.4)

C. lengths_1 -> (lengths_2a OR lengths_2b) -> lengths_3 = N-adjusted intron lengths (chapter 2, section 2.3.5)

D. [(scoring_1a_i AND scoring_1a_ii) OR scoring_1b] = species file for BayesTraits

E. (tree_1a OR tree_1b) -> tree_2 = tree file for BayesTraits

F. C -> D -> E -> processing_1 = analysis of intron lengths using BayesTraits