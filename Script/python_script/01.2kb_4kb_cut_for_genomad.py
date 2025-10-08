from  Bio import SeqIO
import sys,os


virus = sys.argv[1]
summary_file = virus.split('_virus.')[0]+'_virus_summary.tsv'
result_dir = sys.argv[2]
virus_filter = result_dir + '/' + virus.split('/')[-1] + '_filter_2kb_4kb.fna'

virus_seq_dict = SeqIO.to_dict(SeqIO.parse(virus, "fasta"))

with open(summary_file,'r') as f:
    with open(virus_filter,'w') as ff:
        qualified_virus = {}
        for line in f:
            line = line.strip('\n').split('\t')
            if line[0]=='seq_name':
                pass
            else:
                if int(line[1])>=2000:
                    if line[2]=='ITR':
                        qualified_virus[line[0]] = ''
                    elif line[2]=='DTR':
                        qualified_virus[line[0]] = ''
                    elif int(line[1])>=4000:
                        qualified_virus[line[0]] = ''
                    else:
                        #print(line[0],'     short contig')
                        #print(line[:3])
                        pass
                else:
                    #print(line[0], '    <2000')
                    #print(line[:3])
                    pass
        for key in qualified_virus.keys():
            seq = str(virus_seq_dict[key].seq)
            ff.write('>' + key + "\n" + seq + '\n')
