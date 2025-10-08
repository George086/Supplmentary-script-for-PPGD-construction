#！/bin/base 

## Use checkv enviroment（02.checkv.yaml）##
## Use checkv for preliminary quality control ##


for line in `ls ../../Example_input/`
do
mkdir -p ../../Example_output/Checkv_result/${line}
python ../python_script/01.2kb_4kb_cut_for_genomad.py ../../Example_output/Genomad_result/${line}/${line%.*}_summary/${line%.*}_virus.fna ../../Example_output/Checkv_result/${line}
checkv end_to_end ../../Example_output/Checkv_result/${line}/${line%.*}_virus.fna_filter_2kb_4kb.fna ../../Example_output/Checkv_result/${line}/checkv_round1 -t 20 --remove_tmp --quiet -d ../../Database/checkv-db-v1.5
cat ../../Example_output/Checkv_result/${line}/checkv_round1/proviruses.fna ../../Example_output/Checkv_result/${line}/checkv_round1/viruses.fna >../../Example_output/Checkv_result/${line}/checkv_round1/round1_merged_viruses.fna
checkv end_to_end ../../Example_output/Checkv_result/${line}/checkv_round1/round1_merged_viruses.fna ../../Example_output/Checkv_result/${line}/checkv_round2 -t 20 --remove_tmp --quiet -d ../../Database/checkv-db-v1.5
python ../python_script/02.Keep1_Keep2_check.py -c ../../Example_output/Checkv_result/${line} -g ../../Example_output/Genomad_result/${line} -o ../../Example_output/Checkv_result/${line} 
done
