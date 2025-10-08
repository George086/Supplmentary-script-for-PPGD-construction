#！/bin/base 

## Use dramv enviroment（04.dram.yaml）##
## Use dramv for annotation ##


for line in `ls ../../Example_output/Dram_result/split_fna/`
do
singularity run ../../Database/virsorter_software/virsorter2.sif run --seqname-suffix-off --viral-gene-enrich-off --provirus-off --prep-for-dramv  --rm-tmpdir --min-score 0 -i ../../Example_output/Dram_result/split_fna/${line} -w ../../Example_output/Dram_result/split_result/${line}/vs2 -j 20
DRAM-v.py annotate -i ../../Example_output/Dram_result/split_result/${line}/vs2/for-dramv/final-viral-combined-for-dramv.fa -v ../../Example_output/Dram_result/split_result/${line}/vs2/for-dramv/viral-affi-contigs-for-dramv.tab -o ../../Example_output/Dram_result/split_result/${line}/annotate --skip_trnascan --threads 20 --min_contig_size 1000
DRAM-v.py distill -i ../../Example_output/Dram_result/split_result/${line}/annotate/annotations.tsv  -o ../../Example_output/Dram_result/split_result/${line}/distill
done
