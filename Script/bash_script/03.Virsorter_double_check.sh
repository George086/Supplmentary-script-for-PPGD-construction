#!/bin/base

## Use quality control enviroment£¨03.quality_control.yaml£©##
## Use virsorter2 to predict viral sequences ##

for line in `ls ../../Example_input/`
do
singularity run ../../Database/virsorter_software/virsorter2.sif run -i ../../Example_output/Checkv_result/${line}/${line%.fna}_Q1.fna -w ../../Example_output/Virsorter_result/${line} -j 20 --include-groups dsDNAphage,NCLDV,RNA,ssDNA,lavidaviridae
python ../python_script/04.Get_fna_name.py -f1 ../../Example_output/Virsorter_result/${line}/${line}_name.txt -i ../../Example_output/Virsorter_result/${line}/final-viral-combined.fa
seqkit grep -j 20 -f ../../Example_output/Virsorter_result/${line}/${line}_name.txt ../../Example_output/Checkv_result/${line}/${line%.fna}_Q1.fna -o ../../Example_output/Checkv_result/${line}/${line%.fna}_final.fna
done 

## Prepare sequence for dramv ##

python ../python_script/03.merge_keep1_keep2_virus.py -f1 ../../Example_output/Dram_result/clean_virus_seq.fa -f2 ../../Example_output/Dram_result/merge_seq.tsv -c ../../Example_output/Checkv_result/ -s sample
seqkit split ../../Example_output/Dram_result/merge_seq.fna -s 10000 -O ../../Example_output/Dram_result/split_fna
