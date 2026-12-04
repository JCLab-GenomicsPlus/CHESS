open I, "data/samples.txt";
while(<I>){
chomp;
$case=$_;
open IN, "data/vcf/TSVC_variants_IonXpress_$case.vcf";
while(<IN>){
next if $_ =~ /^#/;
($chr, $pos, $id, $ref, $alt) = split /\t/;
$see1{"$chr\_$pos\_$ref\_$alt"}=1;
}
close IN || die;
}
close I || die;

open IN, "/data/jchen/database/maf/GNOMAD_variant_maf.txt"; #hg19
open O, ">data/subset_GNOMAD_variant_maf.txt";
while(<IN>){
        next if $_ =~ /^#/; $line=$_;
        ($chr, $pos, $id, $ref, $alt) = split /\t/;
        $var = "chr$chr\_$pos\_$ref\_$alt";
        next if !exists $see1{$var};
print O $line;
}
close IN || die;
close O || die;
