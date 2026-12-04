$case = "eg";
$eth = $ARGV[0]; # used "NA" in all CAGI challenge data
$dir = "example";
$dir0 = "src";

$maf_cut = 0.05;

system "perl $dir0/add_GNOMAD_and_filter.pl $dir/$case\_candidate_variants_inSEED_cPA_MAF$maf_cut.txt $eth $maf_cut";

