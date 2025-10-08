import csv
import numpy as np
import pandas as pd
import re
import os
import sys
import shlex
from Bio import SeqIO
import argparse

parser = argparse.ArgumentParser(description = "Mobile_OG")
parser.add_argument('--faa','-f',help = 'faa')
parser.add_argument('--csv','-c',help = 'out.csv')
parser.add_argument('--output','-o',help = 'output_path')
args = parser.parse_args()

def table(fdata,ddata={},sep="tab",i=0,*m_tuple):
    with open(fdata) as obj:
        content = obj.readlines()
        for line in content:
            line = line.rstrip("\n")
            if ddata == "":
                ddata = line
            elif not re.match("\#|user_genome|Bin Id|File_fna|Genome|contig_id|Superkindom|Accession|seqname|sample",line):
                if sep == "tab" or "tab_all" in sep:
                    lline = re.split("\t",line)
                    #print(lline)
                elif sep == "tab_space_all":
                    lline = re.split(" |\t",line)
                elif sep == "space" or "space_all" in sep:
                    lline = re.split(" ",line)
                elif sep == "space+":
                    lline = re.split(" +",line)
                elif sep == "comma" or "comma_all" in sep:
                    lline = re.split("\,",line)
                elif sep == ";":
                    lline = re.split("\;|\t",line)
                if m_tuple == ():
                    if sep == "tab_all" or sep == "tab_space_all" or sep == "comma_all":
                        #print(lline)
                        ddata[lline[i]] = [lline[m] for m in range(0,len(lline)) if m != i]
                    elif "all_line" in sep:
                        ddata[lline[i]] = line
                    else:
                        ddata[lline[i]] = ""
                else:
                    if len(m_tuple) == 1:
                        for m in m_tuple:
                            if isinstance(m,str):
                                if lline[i] not in ddata.keys():
                                    ddata[lline[i]] = []
                                lid = re.split("\,",m)
                                for m_id in lid:
                                    if "-" not in m_id:
                                        ddata[lline[i]].append(lline[int(m_id)])
                                    else:
                                        id_start = int(re.split("\-",m_id)[0])
                                        id_end = int(re.split("\-",m_id)[1])
                                        for info_id in range(id_start,id_end+1):
                                            ddata[lline[i]].append(lline[info_id])
                            else:
                                ddata[lline[i]] = lline[m]
                    elif len(m_tuple) == 2:
                        if lline[i] not in ddata.keys():
                            ddata[lline[i]] = {}
                        m = lline[m_tuple[0]]
                        m1 = lline[m_tuple[1]]
                        ddata[lline[i]][m] = m1
                    else:
                        ldata = []
                        for m in m_tuple:
                            ldata.append(lline[m])
                        ddata[lline[i]] = ldata
    return(ddata)

def Re_calculate_summary(f_faa,f_alingment,output_path):

    f_detail_ = output_path + '/re_calculate_v2_detial.txt'
    f_summary_ = output_path + '/re_calculate_v2_summary.txt'
    no_anno_path = output_path + '/no_anno.txt'
    result_list =  output_path + '/suspicious_mobile_OG.txt'
    no_anno = open(no_anno_path,'w')
    protein_dict = {'contig':'num'}
    for fasta in [f_faa]:
        for record in SeqIO.parse(fasta,"fasta"):
            ID = record.id
            ID = ID[0:ID.rfind('-')]
            if(ID in protein_dict):
                protein_dict[ID] += 1
            else:
                protein_dict[ID] = 1

    f_detail = open(f_detail_,'w')
    f_summary = open(f_summary_,'w')

    All_ = table("/dssg/home/acct-trench/trench-6/zcr/CPR/Database/Q2_control/db/mobileOG-db-beatrix-1.6-All.csv",{},"comma_all_line",0)
    All = {re.sub('"','',ID):info for ID,info in All_.items()}

    n=0
    with open(f_alingment,encoding='utf-8-sig') as obj:
        summary_detail_header = ["No.","Final_Sample_Name",'mobile_ID','Contig_ORF_Name','Specific_Contig','ACLAME','PlasmidRefSeq','COMPASS','pVOG','GPD','immedb','ICE','IME','CIME','AICE','ISFinder']
        summary_dic = {"specific_contig":['protein_count','hit_count','ACLAME','PlasmidRefSeq','COMPASS','pVOG','GPD','immedb','ICE','IME','CIME','AICE','ISFinder','Percent ACLAME','Percent PlasmidRefSeq','Percent COMPASS','Percent pVOG','Percent GPD','Percent immedb','Percent ICE','Percent IME','Percent CIME','Percent AICE','Percent ISFinder']}
        row = "No" + '\t'
        for k in range(1,len(summary_detail_header)):
            row = row + summary_detail_header[k] + '\t'
        print(row,file=f_detail)
        obj_csv = csv.DictReader(obj)
        for line in obj_csv:
            No = line['']
            mobile_ID = line['mobileOG ID']
            Contig_ORF_Name = line['Contig/ORF Name']
            Specific_Contig = line['Specific Contig']
            Specific_Contig = Specific_Contig [0:Specific_Contig.rfind('-')]
            Final_Sample_Name = line['Final Sample Name']
            w = [0,0,0,0,0,0,0,0,0,0,0]
            if (mobile_ID in All):
                info = All[mobile_ID]
                str_info = shlex.shlex(info,posix = True )
                str_info.whitespace = ','
                str_info.whitesapce_split = True
                info = list(str_info)
                for i in range(15,26):
                    if(int(info[i])>0):
                        w[i-15] = 1
                row = No + '\t' + Final_Sample_Name + '\t' + mobile_ID + '\t' + Contig_ORF_Name + '\t' + Specific_Contig + '\t'
                for k in range(0,11):
                    row = row + str(w[k]) + '\t'
                print(row,file=f_detail)
                if (Specific_Contig in summary_dic):
                    s_info = summary_dic[Specific_Contig]
                    s_info[1] += 1
                    for i in range(15,26):
                        if(int(info[i])>0):
                            s_info[i-13] += 1
                    pro_count = protein_dict[Specific_Contig]
                    summary_dic[Specific_Contig] = [pro_count,s_info[1],s_info[2],s_info[3],s_info[4],s_info[5],s_info[6],s_info[7],s_info[8],s_info[9],s_info[10],s_info[11],s_info[12],s_info[2]/pro_count,s_info[3]/pro_count,s_info[4]/pro_count,s_info[5]/pro_count,s_info[6]/pro_count,s_info[7]/pro_count,s_info[8]/pro_count,s_info[9]/pro_count,s_info[10]/pro_count,s_info[11]/pro_count,s_info[12]/pro_count]
                else:
                    summary_dic[Specific_Contig] = [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]
                    s_info = summary_dic[Specific_Contig]
                    s_info[1] += 1
                    for i in range(15,26):
                        if(int(info[i])>0):
                            s_info[i-13] += 1
                    pro_count = protein_dict[Specific_Contig]
                    summary_dic[Specific_Contig] = [pro_count,s_info[1],s_info[2],s_info[3],s_info[4],s_info[5],s_info[6],s_info[7],s_info[8],s_info[9],s_info[10],s_info[11],s_info[12],s_info[2]/pro_count,s_info[3]/pro_count,s_info[4]/pro_count,s_info[5]/pro_count,s_info[6]/pro_count,s_info[7]/pro_count,s_info[8]/pro_count,s_info[9]/pro_count,s_info[10]/pro_count,s_info[11]/pro_count,s_info[12]/pro_count]

    for i in summary_dic.keys():
        s_info_ = summary_dic[i]
        row = i + '\t'
        for k in s_info_:
            row = row + str(k) + '\t'
        print(row,file=f_summary)
    f_detail.close()
    f_summary.close()
    no_anno.close()
    
    fout = open(result_list,'w')
    with open(f_summary_) as obj:
        for line in obj:
            line = line.rstrip("\n")
            a = re.split("\t",line)
            if(a[0] != 'specific_contig'):
                if(float(a[15])>0.7 or float(a[16])>0.5 or float(a[19])>0.25 or float(a[20])>0.3 or float(a[24])>0.05 or float(a[21])>0 or float(a[22])>0 or float(a[23])>0):
                    fout.write(a[0] + "\n")
    fout.close()

f_faa = args.faa
f_alingment = args.csv
output_path = args.output

Re_calculate_summary(f_faa,f_alingment,output_path)