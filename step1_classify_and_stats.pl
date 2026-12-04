#! /use/bin/perl
# copyright: J Chen


# read in WGS data, and do Quality control, classification and statistics
# currently NOT using GQ filtering; leave this to the last step

# define samples
$case = "eg";
$dir = "example";
$ori_data = "$dir/$case\_ori_data.vcf";

# variants that have high counts in this CAGI challenge data should be excluded (possible system bias)
$exclude_f{"chrX\t70360603\tC\tT"}=1; # existed in >50% samples
$exclude_f{"chrX\t70360636\tC\tT"}=1; # existed in >50% samples
$exclude_f{"chr6\t157099421\tC\tT"}=1; # existed in >50% samples
#$exclude_f{"chrX\t70360591\tC\tA"}=1; # existed in >30% samples
#$exclude_f{"chr3\t11076218\tG\tGT"}=1; # existed in >30% samples


@use_chr = qw(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM);
map{$use_chr{$_}=1}@use_chr;

# sub-routines
## classify into types
sub classify{
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  *****
# GT:AD:DP:GQ:PL:BX:PS:PQ:JQ:GL
# 1|0:0,2:2:89:89,0:...:1:25:25:0.0,-19.0,-90.0
# 0/1:8,4:12:99:141,0,283:...:1:47:255
	my ($input) = @_;   # () is vital!!!
		my @res; # ID, Genotype, Class, GQ
		my @all_info = split /\t/, $input;
	my @gt; $gt[0]=$all_info[3];
	my @alt = split ",", $all_info[4];
	for $a(0 .. $#alt){
		push @gt, $alt[$a];
	}
	@tmp = split ":", $all_info[8];
	for $i(0 .. $#tmp){
		$id1 = $i if $tmp[$i] eq "GT";
		$id2 = $i if $tmp[$i] eq "GQ";
	}
	@tt = split ":", $all_info[9];
	if($tt[$id1] =~ /\//){
		($n, $m) = split "\/", $tt[$id1];
	}elsif($tt[$id1] =~ /\|/){
	($n, $m) = split /\|/, $tt[$id1];
	}
	if(($n eq ".") || ($m eq ".")){
	$res[0] = "NA"; $res[1] = "NA"; $res[2] = "NA";
	}else{
	if(($n == 0) && ($m == 0)){ # both 0
		$res[0] = $gt[0]."/".$gt[0];
		$res[1] = "Ref_homo"; $res[2] = $tt[$id2];
	}else{
		if($n*$m == 0){ # only one is 0
			if($n == 0){
				$res[0] = $gt[0]."/".$gt[$m];
			}else{
				$res[0] = $gt[0]."/".$gt[$n];
			}
			$res[1] = "Hetero_oneRef"; $res[2] = $tt[$id2];
		}elsif($n eq $m){ # not 0, equal
			$res[0] = $gt[0]."/".$gt[$m];
			$res[1] = "Homo_notRef"; $res[2] = $tt[$id2];              

		}else{
			my @ale; $ale[0]=$gt[$n]; $ale[1]=$gt[$m]; @ale = sort @ale;
			$res[0] = $gt[0]."/".$ale[0].",".$ale[1];
			$res[1] = "Hetero_notRef"; $res[2] = $tt[$id2];
		}
	}
}
$res[3] = $all_info[6];
return @res;
}

# read in WGS data; count all, qc-ed, for each classification
open IN2, "$ori_data";
open O2, ">$dir/$case.vcf" || die;
$i=0; $j=0;
while(<IN2>){
	chomp;
	$tmp = $_;
	next if $tmp =~ /^#/;	
	@ttt = split /\t/, $tmp;
	($gt, $cla, $gq, $filter) = &classify($tmp);
	next if $gt eq "NA";
	$i++;
#next if $cla eq "Ref_homo";
	$j++ if $cla ne "Ref_homo";
	($ref, $alt) = split "\/", $gt;
	if($cla eq "Hetero_notRef"){
		($a1, $a2) = split ",", $alt;
		print O2 "$ttt[0]\t$ttt[1]\t$ttt[2]\t$ref\t$a1\t$gq\t$cla\t$filter\n";
		print O2 "$ttt[0]\t$ttt[1]\t$ttt[2]\t$ref\t$a2\t$gq\t$cla\t$filter\n";
	}else{
		print O2 "$ttt[0]\t$ttt[1]\t$ttt[2]\t$ref\t$alt\t$gq\t$cla\t$filter\n";
	}
}
close IN2;
close O2 || die;
print "sample $case: nonHomoRef/all: $j/$i\n";

# output: genome, QC optional
open I, "$dir/$case.vcf";
open OO, ">$dir/$case\_to_use.vcf";
print OO "#CHROM\tPOS\tID\tREF\tALT\tGQ\tINFO\n";
$exclude = 0;
while(<I>){
	chomp; ($chr, $pos, $id, $ref, $alt, $gq, $cla) = split /\t/; $tmp=$_;
#$exclude ++ if $gq < 10; next if $gq < 10;
	next if $cla eq "Ref_homo";
	next if !exists $use_chr{$chr};
	$exclude ++ if exists $exclude_f{"$chr\t$pos\t$ref\t$alt"};
	next if exists $exclude_f{"$chr\t$pos\t$ref\t$alt"};
	print OO "$tmp\n";
}
close I || die; close OO || die;
print "sample $case, variants excluded due to high occurrence in group: $exclude\n";
system "rm $dir/$case.vcf";


