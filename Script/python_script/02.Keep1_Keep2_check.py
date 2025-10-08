import re
import os
import argparse

parser = argparse.ArgumentParser(description = "Q1")
parser.add_argument('--checkv','-c',help = 'checkv')
parser.add_argument('--genomad','-g',help = 'genomad')
parser.add_argument('--output','-o',help = 'output_path')
args = parser.parse_args()

checkv_summary = args.checkv + "/checkv_round1/quality_summary.tsv"
genomad_summary = args.genomad + "/" + ".".join(args.genomad.split("/")[-1].split(".")[:-1]) + "_summary/"  + ".".join(args.genomad.split("/")[-1].split(".")[:-1])  + "_virus_summary.tsv"
#pass_virus_information = args.output + "/virus_for_dram.txt"
#pass_virus_list = args.output + "/pass_list.txt"
virus_fna = args.checkv + "/checkv_round1/round1_merged_viruses.fna"
result_fna = args.output + "/" + ".".join(args.genomad.split("/")[-1].split(".")[:-1]) +"_Q1.fna"

seq_inf = {}
seq_id = []

with open(checkv_summary) as obj:
    content = obj.readlines()[1:]
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        seq_inf[lline[0]]={"virus_score":0,"n_hallmarks":0,"checkv_viral_genes":lline[5],"checkv_host_genes":lline[6],"provirus":lline[2]}   

with open(genomad_summary) as obj:
    content = obj.readlines()[1:]
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        if lline[0] in seq_inf.keys():
            seq_inf[lline[0]]["virus_score"] = lline[6]
            seq_inf[lline[0]]["n_hallmarks"] = lline[8]

unqualified = 0
for virus, infor in seq_inf.items(): 
    if int(infor["checkv_viral_genes"]) > 0:
        seq_id.append([virus,infor["provirus"]])                  
    elif int(infor["checkv_host_genes"]) == 0 or float(infor["virus_score"]) >= 0.95 or int(infor["n_hallmarks"]) > 2:        
        seq_id.append([virus,infor["provirus"]])
    else:
        unqualified += 1
print('keep1-keep2 unqualified: ',unqualified)

outfna = open(result_fna, "w")
dict_seq = {}
name2name = {}
with open(virus_fna) as fastaf:
    for line in fastaf:
        if line.startswith('>'):         
            name = line.strip('>').split()[0]
            dict_seq[name] = ''
            if '/' in line:
                ori_name = '_'.join(name.split('_')[:-1])
                trim_infor = line.strip('>').split()[1]
                if ori_name not in name2name.keys():
                    name2name[ori_name] = [[name, trim_infor]]
                else:
                    name2name[ori_name].append([name, trim_infor])
            else:
                name2name[name] = name
        else:
            dict_seq[name] += line.replace('\n','')

checkv1_unquali = 0
for name_f in seq_id:
    if name_f[1] == "No":
        vir_n = name_f[0]
        outfna.write('>' + vir_n + '\n')
        outfna.write(dict_seq[vir_n] + '\n')
    elif name_f[1] == "Yes":
        vir_n = name_f[0]
        #print(vir_n)
        for key in name2name[vir_n]:
            #print(vir_n,key,len(dict_seq[key[0]]))
            if len(dict_seq[key[0]]) >= 4000:
                outfna.write('>' + key[0] + ' ' + key[1]+ '\n')
                outfna.write(dict_seq[key[0]] + '\n')
            else:
                checkv1_unquali += 1
                #print(vir_n,key,len(dict_seq[key[0]]))
                #pass
print('checkv1_unquali: ',checkv1_unquali)
outfna.close()
          
