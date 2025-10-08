import argparse

parser = argparse.ArgumentParser(description = "Q2_final_list_virome")
parser.add_argument('--list_for_check','-l',help = 'list')
parser.add_argument('--list_VOG','-v',help = 'VOG')
parser.add_argument('--dram_dir','-d',help = 'dram')
parser.add_argument('--output','-o',help = 'result_list')
parser.add_argument('--virsorter','-g',help = 'virsorter_list')

args = parser.parse_args()

list_for_check = args.list_for_check
vog_list_f = args.list_VOG
result_l = args.output
virsorter_l = args.virsorter


seq_inf = {}
vog_list = []
marker = ["structural","portal","tail","tape measure","tape_measure","tape-measure","head","coat","terminase","baseplate","capsid","spike","lysozyme","holin","endolysin","neck","virion","sheath","plate protein","vertex","whisker"]

with open(list_for_check,"r") as obj:
    content = obj.readlines()
    for line in content:
        line = line.rstrip("\n")
        seq_inf[line] = {"vog":0,"dram":0,"virsorter":0}

with open(vog_list_f,"r") as obj:
    content = obj.readlines()
    for line in content:
        line = line.rstrip("\n")
        vog_list.append(line)

with open(virsorter_l,"r") as obj:
    content = obj.readlines()
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        if lline[0] in seq_inf.keys():
            seq_inf[lline[0]]["virsorter"] = int(lline[2])

outlist = open(result_l,"w+")

for virus in seq_inf.keys():
    print(virus)
    dir_name = "merge_seq.part_" + str(int(((int(virus.split("-")[-1])-1)//10000)+1)).zfill(3) + ".fna"
    Dram_v_anno = args.dram_dir + "/" + dir_name + "/annotate/annotations.tsv"
    check_v_c = 0
    with open(Dram_v_anno) as obj:
        content = obj.readlines()[1:]
        for line in content:
            line = line.rstrip("\n")
            lline = line.split("\t")
            virus_c = "-".join(lline[0].split("-")[:2])
            if virus == virus_c:
                check_v_c = 1
                #print(f"{virus}_found")
            #if virus in seq_inf.keys():
                for d_mark in marker:
                    if d_mark in lline[11] or d_mark in lline[29]:
                        seq_inf[virus]["dram"] = 1 + seq_inf[virus]["dram"]
                        break
                for v_mark in vog_list:
                    if v_mark == lline[28]:
                        seq_inf[virus]["vog"] = 1 + seq_inf[virus]["vog"]
                        break
            #print(f'{virus}_{seq_inf[virus]["vog"]}_{seq_inf[virus]["dram"]}_{seq_inf[virus]["virsorter"]}')
                if seq_inf[virus]["vog"] > 0 or seq_inf[virus]["dram"] > 0 or seq_inf[virus]["virsorter"] > 0:
                    print(f'{virus}\t{seq_inf[virus]["vog"]}\t{seq_inf[virus]["dram"]}\t{seq_inf[virus]["virsorter"]}\tpass')
                    break
                else:
                    print(f'{virus}\t{seq_inf[virus]["vog"]}\t{seq_inf[virus]["dram"]}\t{seq_inf[virus]["virsorter"]}\tremove')
                    outlist.write(f'{virus}\n')
                    break
        if check_v_c == 0:
            print(f"bug!!!not found {virus}")
outlist.close()
