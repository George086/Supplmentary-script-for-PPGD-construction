#£¡/bin/base 

## Use quality control enviroment£¨03.quality_control.yaml£©##
## Find suspicious contigs ##

## DRAM-v suspicious contigs ##

for line in `ls ../../Example_output/Dram_result/split_result/`
do
python ../python_script/05.QC2_dramv_check.py -d ../../Example_output/Dram_result/split_result/${line} -o ../../Example_output/Quality_control_2_result/Dramv_suspect_result/${line}_suspicious_contigs_dramv.txt
done

## MGE ##

for line in `ls ../../Example_output/Dram_result/split_result/`
do
mkdir -p ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}
diamond blastp -q ../../Example_output/Dram_result/split_result/${line}/annotate/genes.faa --db ../../Database/mobile_OG_db/mobile.dmnd --outfmt 6 stitle qtitle pident bitscore slen evalue qlen sstart send qstart qend -o ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}/result.tsv -k 1 --threads 10 -e 1e-5 --query-cover 50 --id 30
python ../python_script/06.QC2_mobile_og_formate.py --o ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}/${line} --i ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}/result.tsv -m ../../Database/mobile_OG_db/mobileOG-db-beatrix-1.6-All.csv
python ../python_script/07.QC2_mobile_og_select.py  -f ../../Example_output/Dram_result/split_result/${line}/annotate/genes.faa -c ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}/${line}.mobileOG.Alignment.Out.csv -o ../../Example_output/Quality_control_2_result/MGE_suspect_result/${line}
done

## Large contigs and get viral marker genes ##

for line in `ls ../../Example_output/Dram_result/split_result/`
do
python ../python_script/12.QC2_large_contigs.py -v ../../Example_output/Dram_result/split_result/${line} -o ../../Example_output/Quality_control_2_result/Viral_marker/${line}_vir_mark.tsv -l ../../Example_output/Quality_control_2_result/Large_contigs_result/${line}.txt
done

## Check suspicious contigs ##

cat ../../Example_output/Quality_control_2_result/Dramv_suspect_result/*_suspicious_contigs_dramv.txt ../../Example_output/Quality_control_2_result/MGE_suspect_result/*/suspicious_mobile_OG.txt ../../Example_output/Quality_control_2_result/Large_contigs_result/*.txt > ../../Example_output/Quality_control_2_result/Check_suspect/Suspect_list.txt
cat ../../Example_output/Quality_control_2_result/Viral_marker/*_vir_mark.tsv > ../../Example_output/Quality_control_2_result/Viral_marker/Vir_mark.tsv 
python ../python_script/13.QC2_check_sus.py -l ../../Example_output/Quality_control_2_result/Check_suspect/Suspect_list.txt -v ../../Database/VOG_list/vog_virus_only -d ../../Example_output/Dram_result/split_result/ -o ../../Example_output/Quality_control_2_result/Check_suspect/remove_sus_result.txt -g ../../Example_output/Quality_control_2_result/Viral_marker/Vir_mark.tsv 

## Find phix174 contamination ##

for line in `ls ../../Example_output/Dram_result/split_fna/`
do
blastn -query ../../Example_output/Dram_result/split_fna/${line} -db ../../Database/phix174_db/phi174 -outfmt '6 std qlen slen' -max_target_seqs 10000 -out ../../Example_output/Quality_control_2_result/phix174_result/${line}.tsv -num_threads 20
done
cat ../../Example_output/Quality_control_2_result/phix174_result/*.tsv > ../../Example_output/Quality_control_2_result/phix174_result/merge.tsv
python ../python_script/09.QC2_phix174_anical.py -i ../../Example_output/Quality_control_2_result/phix174_result/merge.tsv -o ../../Example_output/Quality_control_2_result/phix174_result/anti.tsv
python ../python_script/10.QC2_phix174_select.py -i ../../Example_output/Quality_control_2_result/phix174_result/anti.tsv -o ../../Example_output/Quality_control_2_result/phix174_result/result.tsv

## Find human contamination ##

for line in `ls ../../Example_output/Dram_result/split_result/`
do
blastn -query ../../Example_output/Dram_result/split_result/${line}/annotate/genes.fna -db ../../Database/human_db/hg -outfmt "6 qseqid sseqid pident evalue length slen qlen"  -evalue 1e-5 -perc_identity 97 -num_threads 20 -out ../../Example_output/Quality_control_2_result/Human_contamination_result/${line}_check.txt
python ../python_script/08.QC2_human_contanimation.py -d ../../Example_output/Dram_result/split_result/${line} -t ../../Example_output/Quality_control_2_result/Human_contamination_result/${line}_check.txt -o ../../Example_output/Quality_control_2_result/Human_contamination_result/${line}_human_seq_r
done
cat ../../Example_output/Quality_control_2_result/Human_contamination_result/*_human_seq_r.txt | awk '{print $1}' > ../../Example_output/Quality_control_2_result/Human_contamination_result/Human_seq_r.txt

## Find GTA contamination ##

for line in `ls ../../Example_output/Dram_result/split_result/`
do
python ../python_script/11.QC2_GTA_check.py -d ../../Example_output/Dram_result/split_result/${line} -l ../../Example_output/Quality_control_2_result/GTA_result/output/${line}/results.out >> ../../Example_output/Quality_control_2_result/GTA_result/GTA_remove.txt
done

## Merge result ##

cat ../../Example_output/Quality_control_2_result/GTA_result/GTA_remove.txt ../../Example_output/Quality_control_2_result/Human_contamination_result/Human_seq_r.txt ../../Example_output/Quality_control_2_result/Check_suspect/remove_sus_result.txt ../../Example_output/Quality_control_2_result/phix174_result/result.tsv > ../../Example_output/Quality_control_2_result/Combine_result/remove_list.txt
seqkit grep -v -j 20 -f ../../Example_output/Quality_control_2_result/Combine_result/remove_list.txt ../../Example_output/Dram_result/merge_seq.fna -o ../../Example_output/Quality_control_2_result/Combine_result/clean_virus_seq.fna
