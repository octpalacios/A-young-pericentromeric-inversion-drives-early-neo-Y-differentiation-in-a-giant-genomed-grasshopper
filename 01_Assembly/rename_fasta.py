# All you need is a txt file that holds old names in field 1 and new names in field 2 separated by a comma as stored as a csv file. You can get the old names from a FASTA file by using grep '^>' <file.fasta>. Create a new name field as you want in the edited FASTA. Here is what it should look like:
#scaffold_1,chr1
#scaffold_2,chr2
#scaffold_3,chr3

# Usage:
#python rename_fasta.py -h
#python rename_fasta.py --mapping-file <path-to-csv-file> -i <path-to-original-FASTA-file> -o <path-to-edited-FASTA-file>

import sys
import argparse
import csv

parser = argparse.ArgumentParser()
parser.add_argument("--mapping-file", metavar="F",
      type=argparse.FileType("r"), required=True,
      help="A csv mapping file containing 2 columns - 'old-name,new-name'")
parser.add_argument("-i", type=argparse.FileType("r"), default=sys.stdin,
      help="The input fasta file (default: stdin)")
parser.add_argument("-o", type=argparse.FileType("w"), default=sys.stdout,
      help="The output fasta file (default: stdout)")

args = parser.parse_args()

# args.mapping_file is a csv with 2 columnes 'old-name,new-name' 
# The <old-name> in input fasta will be replaced by <new-name>_<old_name>
mapping = {}
for old_name, new_name in csv.reader(args.mapping_file, dialect=csv.excel):
    mapping[old_name] = new_name

for line in args.i:
    if line.startswith(">"):
        name = line[1:].strip()
        if name in mapping:
            line = '>' + mapping[name] + '\n'
    args.o.write(line)
  
