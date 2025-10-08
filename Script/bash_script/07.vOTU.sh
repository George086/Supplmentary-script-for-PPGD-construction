#£¡/bin/base 

## Use quality control enviroment£¨03.quality_control.yaml£©##
## Get vOTU ##

makeblastdb -in ../../Example_output/Quality_control_2_result/Combine_result/clean_virus_seq.fna -dbtype nucl -out ../../Example_output/vOTU_result/db/all_seq
seqkit split -j 20 ../../Example_output/Quality_control_2_result/Combine_result/clean_virus_seq.fna -s 10000 -O ../../Example_output/vOTU_result/split_fna/
for line in `ls ../../Example_output/vOTU_result/split_fna/`
do
blastn -query ../../Example_output/vOTU_result/split_fna/${line} -db ../../Example_output/vOTU_result/db/all_seq -outfmt '6 std qlen slen' -max_target_seqs 10000 -out ../../Example_output/vOTU_result/split_result/${line}.tsv -num_threads 20
python ../python_script/14.vOTU_anicalc.py -i ../../Example_output/vOTU_result/split_result/${line}.tsv -o ../../Example_output/vOTU_result/split_result/ani_${line}.tsv
done
echo 'qname	tname	num_alns	pid	qcov	tcov' >  ../../Example_output/vOTU_result/split_result/ani_merge.tsv
cat ../../Example_output/vOTU_result/split_result/ani_${line}.tsv >> ../../Example_output/vOTU_result/split_result/ani_merge.tsv
python ../python_script/15.vOTU_aniclust.py --fna ../../Example_output/Quality_control_2_result/Combine_result/clean_virus_seq.fna --ani ../../Example_output/vOTU_result/split_result/ani_merge.tsv --out ../../Example_output/vOTU_result/clusters.tsv --min_ani 95 --min_tcov 85 --min_qcov 0
python ../python_script/16.vOTU_get_fna.py -f ../../Example_output/Quality_control_2_result/Combine_result/clean_virus_seq.fna -c ../../Example_output/vOTU_result/clusters.tsv -o ../../Example_output/vOTU_result/vOTU.fna