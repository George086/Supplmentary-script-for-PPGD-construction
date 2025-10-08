import argparse
from Bio import SeqIO
import re
import os
import sys

parser = argparse.ArgumentParser(description = "Q2-Dram_v_suspect")
parser.add_argument('--dram','-d',help = 'Dram_folder')
parser.add_argument('--output','-o',help = 'output_path')
args = parser.parse_args()

Dram_v_anno = args.dram + "/annotate/annotations.tsv"
faa_file = args.dram + "/annotate/genes.faa"

sus_contigs = []

seq_inf = {}
sus_list = ["carbohydrate kinase","carbohydrate-kinase","glycosyltransferase","glycosyl transferase","glycosyl transferaseendonuclease","nucleotide sugar epimerase","nucleotide sugar-epimerase","nucleotide-sugar epimerase","nucleotide-sugar-epimerase","nucleotidyltransferase","nucleotidyl transferase","nucleotidyl-transferase","plasmid stability","endonuclease"]

with open(Dram_v_anno) as obj:
    content = obj.readlines()[1:]
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        virus = "-".join(lline[0].split("-")[:2])
        if virus not in seq_inf.keys():
            seq_inf[virus] = 0
        for sus_item in sus_list:
            if sus_item in line.lower():
                seq_inf[virus] += 1
                break

protein_inf = {}

for fasta in [faa_file]:
    for record in SeqIO.parse(fasta,"fasta"):
        ID = record.id
        ID = ID[0:ID.rfind('-')]
        if(ID in protein_inf):
            protein_inf[ID] += 1
        else:
            protein_inf[ID] = 1      

result_list = args.output 

result = open(result_list,"w")
for contigs in seq_inf.keys():
        score = int(seq_inf[contigs])/int(protein_inf[contigs])
        if score > 0.15:
            result.write(f"{contigs}\n")
            sus_contigs.append(contigs)
result.close()

