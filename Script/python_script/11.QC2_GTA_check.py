import argparse

parser = argparse.ArgumentParser(description = "check_GTA")
parser.add_argument('--list_for_check','-l',help = 'list')
parser.add_argument('--dram','-d',help = 'list')
args = parser.parse_args()

list_for_check = args.list_for_check
dramv = args.dram + "/annotate/annotations.tsv"

cou = {}
num = 0

with open(list_for_check,"r") as obj:
    with open (dramv,"r") as get_l:
        content = obj.readlines()
        dram_inf = get_l.readlines()[1:]
        for line in content:
            line = line.rstrip("\n")
            if line.startswith('>'):
                line = line.lstrip(">")
                lline = line.split("-")
                virus = "-".join(lline[:2])
                gene = line.split(" ")[0]
                if "GTA" in line:                
                    if virus not in cou.keys():
                        for gene_t in dram_inf:
                            name = gene_t.split("\t")[0]
                            if name == gene:
                                strat = gene_t.split("\t")[4]
                                end = gene_t.split("\t")[5]
                                break
                        cou[virus] = {"num":1,"gene":[gene],"start":[int(strat)],"end":[int(end)]}
                    else:
                        for gene_t in dram_inf:
                            name = gene_t.split("\t")[0]
                            if name == gene:
                                strat = gene_t.split("\t")[4]
                                end = gene_t.split("\t")[5]
                                break
                        cou[virus]["num"] += 1
                        cou[virus]["gene"].append(gene)   
                        cou[virus]["start"].append(int(strat))                           
                        cou[virus]["end"].append(int(end))          


check = 0
c = 0
for i in cou.keys():
    if cou[i]["num"] >= 6:
        cou[i]["start"] = sorted(cou[i]["start"])
        cou[i]["end"] = sorted(cou[i]["end"])
        for ii in range(cou[i]["num"]-1):
            if cou[i]["start"][ii+1] - cou[i]["end"][ii] > 8000:
                check = 1
                break
            else:
                check = 0
        if check == 0:
            print(i)
            c += 1

















