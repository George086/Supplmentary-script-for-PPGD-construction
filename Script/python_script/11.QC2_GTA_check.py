import argparse

parser = argparse.ArgumentParser(description = "check_GTA")
parser.add_argument('--list_for_check', '-l', required = True, help = 'GTA result list')
parser.add_argument('--dram', '-d', required = True, help = 'DRAM-v result directory')
args = parser.parse_args()

list_for_check = args.list_for_check
dramv = args.dram + "/annotate/annotations.tsv"

cou = {}
with open(list_for_check, "r") as obj:
    for line in obj:
        if line.startswith('>') and "GTA" in line:
            gene = line[1:].split()[0]
            virus = "-".join(gene.split("-")[:2])
            if virus not in cou:
                cou[virus] = {}
            cou[virus][gene] = None

with open(dramv, "r") as get_l:
    next(get_l, None)
    for line in get_l:
        fields = line.rstrip("\n").split("\t")
        gene = fields[0]
        virus = "-".join(gene.split("-")[:2])
        if virus in cou and gene in cou[virus]:
            start = int(fields[4])
            end = int(fields[5])
            cou[virus][gene] = (min(start, end), max(start, end))

for virus, genes in cou.items():
    for gene, coords in genes.items():
        if coords is None:
            parser.error("Missing DRAM-v coordinates for " + gene)

for virus, genes in cou.items():
    if len(genes) >= 6:
        hits = sorted(genes.values())
        count = 1
        for i in range(1, len(hits)):
            gap = hits[i][0] - hits[i - 1][1]
            if gap < 8000:
                count += 1
            else:
                count = 1
            if count >= 6:
                print(virus)
                break
