#£¡/bin/base 

## Use gta_hunter enviroment£¨05.GTA_hunter.yaml£©##
## Prepare for QC2 ##

for line in `ls ../../Example_output/Dram_result/split_fna/`
do
cat ../../Example_output/Dram_result/split_result/${line}/annotate/genes.faa | sed 's/\*//g' > ../../Example_output/Quality_control_2_result/GTA_result/GTA_protein/${line%.fna}.faa
cd ../../Database/GTA_hunter_sofeware/
mkdir -p ../../Example_output/Quality_control_2_result/GTA_result/output/${line}
python GTA_Hunter.py -b -q ../../Example_output/Quality_control_2_result/GTA_result/GTA_protein/${line%.fna}.faa -o ../../Example_output/Quality_control_2_result/GTA_result/output/${line} -O
done

