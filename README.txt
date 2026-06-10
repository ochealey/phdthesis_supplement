1. INTRODUCTION

This repository contains code produced for chapter 3 of my thesis - see that work for more details on the context, and the specific packages used. Information on each specific program can also be found in its header.

Below is a brief explanation of how to implement the procedures discussed in that chapter. Note that some information produced in chapter 2 of my thesis is required - see that chapter and the associated code for more details on producing this data. Command-line BLAST (https://blast.ncbi.nlm.nih.gov/Blast.cgi), RepeatMasker (https://www.repeatmasker.org/), and online FIMO (https://meme-suite.org/meme/tools/fimo) are also used.

2. RETRIEVING INSERTION SEQUENCES

To extract the insertion sequences from a set of files, use the fasta_1 program. This program requires:

- a set of FASTA files containing the complete regions of interest (see chapter 2)
- a list of files to access and the sections of the regions to be retrieved. This was produced manually.

Essentially, it is a general program to take whole or partial sequences from one or more FASTA files and collate them into a single FASTA file.

3. FINDING HOMOLOGY BETWEEN SEQUENCES

To find homology between sequences, use the 'homology' programs:

- homology_1 accesses command-line BLAST to BLAST a set of query sequences against a set of database sequences or existing BLAST database, then filters the output to produce a table of significant hits for each search 

If some hits against query and database are expected (e.g. when BLASTing insertions against each other, they can then be categorised:

- homology_2 categorises the table of hits produced in homology_1 as autologous (the query matched the same sequence in the database); expected and present; expected but not present; and unexpected. A manually curated list of sequences expected to show homology must be provided for this.

4. FINDING REPETITIVE SEQUENCES

To summarise RepeatMasker output of a list of repetitive sequences found in a set of sequences (e.g. the set of insertions), use the 'repeat' programs:

- repeat_1a takes the RepeatMasker output and gives the (%) coverage, number of (unique) hits and names of hits for each sequence
- repeat_1b takes the RepeatMasker output and gives the (%) coverage, number of (unique) hits and names of hits for each sequence, with the additional option to determine the number and % of a particular TE type. The TE type will need to be manually determined, as RepeatMasker will not provide it.

Statistics for shared insertions can then be collated:

- repeat_2a collates shared insertions in the summaries from the repeat_1a program, and gives the average and standard deviation for each statistic. Unique insertions will be included without change.
- repeat_2b collates shared insertions in the summaries from the repeat_1b program, and gives the average and standard deviation for each statistic. Unique insertions will be included without change.

5. FINDING TFBSs

To summarise FIMO output of a list of transcription factor binding sites (TFBSs) found in a set of sequences (e.g. the set of insertions), use the 'tfbs' programs:

- tfbs_1 filters by the false discovery rate, and summarises the number of each TFBS found in each sequence
- tfbs_2 gives the number of binding sites found in (insertions from) red vs non-red species for each transcription factor
