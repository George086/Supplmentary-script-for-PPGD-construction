import argparse

parser = argparse.ArgumentParser(description = "Q2")
parser.add_argument('--dramv','-v',help = 'dramv')
parser.add_argument('--output','-o',help = 'output_path_list')
parser.add_argument('--list','-l',help = 'list')
args = parser.parse_args()

vir_summary = args.dramv + "/vs2/final-viral-score.tsv"
output_tsv = args.output
output_list = args.list

seq_inf = {}

with open(vir_summary) as obj:
    content = obj.readlines()[1:]
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        seq_inf[lline[0]] = {"score":lline[3],"hallmark":lline[6],'length':lline[5]}

output = open(output_tsv,"w")
output_l = open(output_list,"w")
for virus in seq_inf.keys():
    output.write(f"{virus}\t{seq_inf[virus]['length']}\t{seq_inf[virus]['hallmark']}\n")
    if int(seq_inf[virus]['length']) > 200000 and int(seq_inf[virus]['hallmark']) == 0 and float(seq_inf[virus]['score']) < 0.9:
        output_l.write(f"{virus}\n")
output.close()
output_l.close()