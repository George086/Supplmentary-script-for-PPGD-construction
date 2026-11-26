import sys
import re
import os
import argparse

parser = argparse.ArgumentParser(description = "Merge fna")
parser.add_argument('--f1','-f1',help = 'Output fna')
parser.add_argument('--f2','-f2',help = 'Output tsv')
parser.add_argument('--checkv','-c',help = 'checkv_path')
parser.add_argument('--sample','-s',help = 'Sample name')
args = parser.parse_args()

f1_path = args.f1
f2_path = args.f2
checkv_path = args.checkv
sample_name = args.sample

f1=open(f1_path,'w')
f2=open(f2_path,'w')

count = 0

def merge_virus(path,source):
    global count
    count2=0
    count3=0
    for i in os.listdir(path):
        if i.endswith('.fna'):
            count3+=1
            if count3 %10 ==0:
                print(source+'-count3: ',count3)
            sample = i.split('.fna')[0].split('.contigs')[0]
            path2 = path + '/' + i + '/' + i.split('.fna')[0] + '_final.fna'
            try:
                with open(path2,'r') as f:
                    for j in f:
                        if j.startswith('>'):
                            count+=1
                            count2+=1
                            rename = 'MVP-' + str(count)
                            f1.write('>' + rename + '\n')
                            j=j.strip('\n').strip('>')
                            f2.write(rename+'\t'+j+'\t'+sample+'\t'+source+'\n')
                        else:
                            f1.write(j)
            except:
                pass
    print(source+'-virus', count2)

merge_virus(checkv_path,sample_name)
f1.close()
f2.close()
