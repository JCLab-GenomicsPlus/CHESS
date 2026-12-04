#! /use/bin/perl
# copyright: J Chen

$case = "eg";
$dir0 = "src";
$dir = "example";

@dis = qw(
                ataxic_gait
		ataxia
                autism_spectrum_disorder
                epilepsy
                hypotonia
                intellectual_disability
                macrocephaly
                microcephaly
         );


for $dis(@dis){
system "perl $dir0/gene_variant_scoring.pl singleGene $dir $case $dir/$case\_candidate_variants_inSEED_cPA_MAF0.05.txt_furtherAnno.txt $dis";
}
