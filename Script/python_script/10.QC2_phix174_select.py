import re
import os
import argparse

parser = argparse.ArgumentParser(description = "phi174_Q2")
parser.add_argument('--input_path','-i',help = 'input')
parser.add_argument('--output','-o',help = 'output_path')
args = parser.parse_args()

input_path = args.input_path
out_file = args.output

seq={}

with open(input_path) as obj:
    content = obj.readlines()[1:]
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        if float(lline[3]) > 95 and float(lline[5]) > 85:
                seq[lline[0]]={"pid":lline[3],"tcov":lline[5]}

result = open(out_file,"w")
for line in seq.keys():
    result.write(f"{line}\n")
result.close()
