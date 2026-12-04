#! /use/bin/perl
# copyright: J Chen


# run vep process

$case = "eg";
$dir = "example";

system "perl /dir-to-vep/ensembl-vep/vep  --input_file $dir/$case\_to_use.vcf --output_file $dir/$case\_vep_anno.vcf --assembly GRCh37 --everything  --vcf --offline --cache --merged --hgvs --shift_hgvs 0 --force_overwrite --dont_skip --plugin CADD --use_given_ref"; 
# note that --merged include both ensembl and refseq, VEP for the later not very accurate
