import sys
import re
import os
import argparse

parser = argparse.ArgumentParser(description = "Name list")
parser.add_argument('--f1','-f1',help = 'Output list')
parser.add_argument('--input','-i',help = 'input fna file')
args = parser.parse_args()

f1_path = args.f1
input_path = args.input

f1=open(f1_path,'w')

def merge_virus(path):
    with open(path,'r') as f:
        for j in f:
            if j.startswith('>'):
                rename = j.split("||")[0].lstrip(">")
                f1.write(rename + '\n')
            else:
                #f1.write(j)
                pass
merge_virus(input_path)
f1.close()

