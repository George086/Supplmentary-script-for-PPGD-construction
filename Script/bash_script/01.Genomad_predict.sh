#！/bin/base

## Use genomad enviroment（01.genomad.yaml）##
## Use genomad to predict viral sequences from assembled contigs ##


for line in `ls ../../Example_input/`
do
genomad end-to-end --cleanup --threads 20 ../../Example_input/${line} ../../Example_output/Genomad_result/${line} ../../Database/genomad_db/ 
done
