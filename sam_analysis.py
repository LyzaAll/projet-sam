#!/usr/bin/python3
# -*- coding: utf-8 -*-

__authors__ = ("Stacy OBATSA", "Lyza ALLAOUI")
__contact__ = ("stacy.obatsa@etu.umontpellier.fr", "lyza.allaoui@etu.umontpellier.fr")
__version__ = "1.0.0"
__date__ = "12/17/2026"
__licence__ = """This program is free software: you can redistribute it and/or modify
        it under the terms of the GNU General Public License as published by
        the Free Software Foundation, either version 3 of the License, or
        (at your option) any later version.
        This program is distributed in the hope that it will be useful,
        but WITHOUT ANY WARRANTY; without even the implied warranty of
        MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
        GNU General Public License for more details.
        You should have received a copy of the GNU General Public License
        along with this program. If not, see <https://www.gnu.org/licenses/>."""


    ### USAGE:
        ## python3 sam_analysis.py <file.sam>
        ## Analyse a SAM file and print the summary of badly mapped reads
        ## in the terminal.

    ### EXAMPLE:
        ## python3 sam_analysis.py mapping.sam

############### IMPORT MODULES ###############

import sys
import os
import random
import matplotlib.pyplot as plt


############### FUNCTIONS ###############


#### Check the input file ####

def check_file(filename):

    # Check that the file exists
    if not os.path.exists(filename):
        print("Error: the file", filename, "does not exist.")
        sys.exit(1)

    # Check that it is a file and not a directory
    if not os.path.isfile(filename):
        print("Error:", filename, "is not a file.")
        sys.exit(1)

    # Check that the file is readable
    if not os.access(filename, os.R_OK):
        print("Error: the file", filename, "is not readable.")
        sys.exit(1)

    # Check that the file is not empty
    if os.path.getsize(filename) == 0:
        print("Error: the file", filename, "is empty.")
        sys.exit(1)


#### Check if a read is unmapped ####

def is_unmapped(sam_line):

    flag = int(sam_line[1])

    if flag & 4:
        return True
    else:
        return False


#### Check if a read is partially mapped ####

def is_partially_mapped(sam_line):

    cigar = sam_line[5]

    if not is_unmapped(sam_line) and "S" in cigar:
        return True
    else:
        return False


#### Check if a read is fully mapped ####

def is_fully_mapped(sam_line):

    if not is_unmapped(sam_line) and not is_partially_mapped(sam_line):
        return True
    else:
        return False


#### Check if two lines belong to a read pair ####

def is_read_pair(sam_line1, sam_line2):

    flag1 = int(sam_line1[1])
    flag2 = int(sam_line2[1])

    if (flag1 & 64 and flag2 & 128) or \
       (flag1 & 128 and flag2 & 64):
        return True
    else:
        return False


#### Get the CIGAR motif (the CIGAR without the numbers) ####
# Example: 94M1D6M -> MDM, 97M3S -> MS

def get_cigar_motif(cigar):

    motif = ""

    for character in cigar:
        if not character.isdigit():
            motif = motif + character

    return motif


#### Strip plot of the MAPQ values for each CIGAR motif ####

def plot_mapq_by_cigar(alignments):

    # Dictionary: key = CIGAR motif, value = list of MAPQ values
    mapq_by_motif = {}

    for sam_line in alignments:

        motif = get_cigar_motif(sam_line[5])
        mapq = int(sam_line[4])

        if motif not in mapq_by_motif:
            mapq_by_motif[motif] = []

        mapq_by_motif[motif].append(mapq)

    # One column of points per motif, with a small random shift (jitter)
    motifs = list(mapq_by_motif.keys())

    for position, motif in enumerate(motifs):

        x_values = []

        for value in mapq_by_motif[motif]:
            x_values.append(position + random.uniform(-0.3, 0.3))

        plt.scatter(x_values, mapq_by_motif[motif], s=15, alpha=0.4)

    plt.xticks(range(len(motifs)), motifs)
    plt.xlabel("CIGAR motif")
    plt.ylabel("MAPQ")
    plt.title("MAPQ values according to the CIGAR motif")
    plt.savefig("MAPQ_CIGAR.png")

    print("\nGraph saved in: MAPQ_CIGAR.png")


#### Read and analyse the SAM file ####

def read_sam_file(filename):

    count_unmapped = 0
    count_partial = 0
    count_full_partial_pairs = 0
    count_full_unmapped_pairs = 0

    alignments = []

    with open(filename, "r") as file:

        for line in file:

            # Skip header lines
            if line.startswith("@"):
                continue

            # Separate columns
            col_line = line.split("\t")

            # Store alignment lines
            alignments.append(col_line)

            # Count unmapped reads
            if is_unmapped(col_line):
                count_unmapped += 1

            # Count partially mapped reads
            if is_partially_mapped(col_line):
                count_partial += 1
                print("Partially mapped:",
                      col_line[0], col_line[1], col_line[5])


    #### Group lines by QNAME ####

    read_pairs = {}

    for sam_line in alignments:

        qname = sam_line[0]

        if qname not in read_pairs:
            read_pairs[qname] = []

        read_pairs[qname].append(sam_line)


    #### Identify pairs with one fully mapped and one unmapped read ####

    for qname, pair_lines in read_pairs.items():

        if len(pair_lines) == 2 and is_read_pair(pair_lines[0], pair_lines[1]):

            sam_line1 = pair_lines[0]
            sam_line2 = pair_lines[1]

            flag1 = int(sam_line1[1])
            flag2 = int(sam_line2[1])

            if (is_fully_mapped(sam_line1) and is_unmapped(sam_line2)
                and flag1 & 8 and flag2 & 4) or \
               (is_fully_mapped(sam_line2) and is_unmapped(sam_line1)
                and flag2 & 8 and flag1 & 4):

                count_full_unmapped_pairs += 1


    #### Identify pairs with one fully mapped and one partially mapped read ####

    for qname, pair_lines in read_pairs.items():

        if len(pair_lines) == 2 and is_read_pair(pair_lines[0], pair_lines[1]):

            sam_line1 = pair_lines[0]
            sam_line2 = pair_lines[1]

            if (is_fully_mapped(sam_line1) and is_partially_mapped(sam_line2)) or \
               (is_fully_mapped(sam_line2) and is_partially_mapped(sam_line1)):

                count_full_partial_pairs += 1


    #### Summary of the results ####

    print("\nSummary of results:")
    print("Unmapped reads:", count_unmapped)
    print("Partially mapped reads:", count_partial)
    print("Fully mapped + unmapped pairs:", count_full_unmapped_pairs)
    print("Fully mapped + partially mapped pairs:", count_full_partial_pairs)

    return alignments


#### Main function ####

def main(filename):

    check_file(filename)
    alignments = read_sam_file(filename)
    plot_mapq_by_cigar(alignments)


############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":

    # Check the number of arguments: the script name + the SAM file
    if len(sys.argv) < 2:
        print("Error: you must give a SAM file.")
        print("Usage: python3 sam_analysis.py mapping.sam")
        sys.exit(1)

    main(sys.argv[1])
