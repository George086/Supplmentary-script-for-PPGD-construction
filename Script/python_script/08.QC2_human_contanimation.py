import re
import os
import argparse
from Bio import SeqIO
import sys


parser = argparse.ArgumentParser(description = "Human_Q2")
parser.add_argument('--result','-t',help = 'result')
parser.add_argument('--output','-o',help = 'output_path')
parser.add_argument('--dram','-d',help = 'Dram_folder')
args = parser.parse_args()

result = args.result
faa_file = args.dram + "/annotate/genes.faa"

protein_inf = {}

#The following code with faa is used for getting details
for fasta in [faa_file]:
    for record in SeqIO.parse(fasta,"fasta"):
        ID = record.id
        ID = ID[0:ID.rfind('-')]
        if(ID in protein_inf):
            protein_inf[ID] += 1
        else:
            protein_inf[ID] = 1 

pass_s = float(2/3)

line_a = []

with open(result) as obj:
    content = obj.readlines()
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        if int(lline[4]) <100:
            score = float(int(lline[4])/int(lline[6]))
            if score >= pass_s:
                line_a.append(line)
        else:
            line_a.append(line)

remove_seq = {}
check = []

if line_a != []:
    for line in line_a:
        line = line.rstrip("\n")
        lline = line.split("\t")
        name = lline[0]
        virus_name = "-".join(lline[0].split("-")[:2])
        if virus_name not in remove_seq.keys():
            remove_seq[virus_name] = 1
            check.append(name)
        else:
            if name not in check:
                remove_seq[virus_name] = remove_seq[virus_name] + 1

score_c = {}

for i in remove_seq.keys():
    sus = remove_seq[i]
    pro = protein_inf[i]
    cou = float(int(sus)/int(pro))
    score_c[i] = str(cou)

result = open(args.output + ".txt","w")
for i in score_c.keys():
    result.write(f"{i}\t{remove_seq[i]}\t{protein_inf[i]}\t{score_c[i]}\n")
result.close()




