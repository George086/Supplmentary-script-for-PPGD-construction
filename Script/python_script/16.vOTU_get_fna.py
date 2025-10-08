import argparse

parser = argparse.ArgumentParser(description = "get vOTU")
parser.add_argument('--input_fna','-f',help = 'fna')
parser.add_argument('--input_clust','-c',help = 'clust file')
parser.add_argument('--output','-o',help = 'output fna')
args = parser.parse_args()

input_fna = args.input_fna
input_clust = args.input_clust
output= args.output

def read_fna_file(file_path):
    sequences = {}
    with open(file_path, 'r') as file:
        seq_id = None
        sequence = []
        
        for line in file:
            line = line.strip()  
            if line.startswith('>'):  
                if seq_id is not None:  
                    sequences[seq_id] = ''.join(sequence)  
                seq_id = line[1:]  
                sequence = []  
            else:
                sequence.append(line)  
        
        if seq_id is not None:  
            sequences[seq_id] = ''.join(sequence)
    
    return sequences

num = 1
clust = {}
with open(input_clust) as obj:
    content = obj.readlines()
    for line in content:
        line = line.rstrip("\n")
        lline = line.split("\t")
        clust_name = f"vOTU_{num} {lline[0]}"
        clust[lline[0]] = clust_name
        num += 1   

seq = read_fna_file(input_fna)

file_out = open(output,"w")
for vir in clust.keys():
    file_out.write(f">{clust[vir]}\n")
    file_out.write(f"{seq[vir]}\n")
file_out.close()