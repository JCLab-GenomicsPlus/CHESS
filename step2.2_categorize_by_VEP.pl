#! /use/bin/perl
# copyright: J Chen
# you may write your own script to achieve the same output file format
# only intended for the CAGI challenge example dataset; if used for other datasets, you should debug according to your own input datasets

# variants of interest are in genelist m10K 1K regions
# currently using this criteria: AF <=0.05, or no MAF at all

# define samples
$case = "eg";
$dir = "example";

$maf_cut = 0.05;
$genelist_file = "supporting_info/SeedGenes.bed";
$pc_gene_file = "supporting_info/Homo_sapiens.GRCh37.87.PC.genes.bed";
@use_chr = qw(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM);
map{$use_chr{$_}=1}@use_chr;

# define PA (protein-altering) consequences to use
$pa_terms{"transcript_ablation"}=1; $pa_terms{"splice_acceptor_variant"}=1; $pa_terms{"splice_donor_variant"}=1;
$pa_terms{"stop_gained"}=1; $pa_terms{"stop_lost"}=1; $pa_terms{"frameshift_variant"}=1;
$pa_terms{"start_lost"}=1; $pa_terms{"transcript_amplification"}=1;  $pa_terms{"inframe_insertion"}=1;
$pa_terms{"inframe_deletion"}=1; $pa_terms{"missense_variant"}=1; $pa_terms{"protein_altering_variant"}=1; 
$pa_terms{"incomplete_terminal_codon_variant"}=1; 
$pa_terms{"coding_sequence_variant"}=1;
map{$all_terms{$_}=1}(keys %pa_terms);
$all_terms{"synonymous_variant"}=1;

# from VEP annotation, subset those in genelist regions
open IN, "$dir/$case\_vep_anno.vcf";
open O, ">$dir/$case\_tmp.bed";
$i=0; undef %see;
### get the col numbers of AF
$t1=<IN>; $t2=<IN>;
die "INFO not in row 2!!!\n" if $t2 !~ /##INFO/;
@tt2 = split /\|/, $t2; 
for $j(0 .. $#tt2){
	$n_maf1 = $j if $tt2[$j] eq "AF"; 
}
### read in start
while(<IN>){
	chomp; $tmp = $_;
	next if $tmp =~ /^#/;
	($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $tmp;
	next if (!exists $use_chr{$chr});
	$i ++;
	@info = split ",", $info;
	@anno = split /\|/, $info[0];
	undef $alt_alt;
	@ref = split "", $ref; @alt = split "", $alt;
	if($#alt > $#ref){ # insertion
		$alt_alt = join "", @alt[($#ref+1) .. $#alt];
	}else{
		if($#alt < $#ref){ # deletion
			$alt_alt = "-";
		}
	}
	$test = 0;$e=0; undef @a;
	$a[0] = $anno[$n_maf1]; 
	for $a(@a){
		$a =~ s/,|;/&/;
		@aa = split "&", $a;
		for $aa(@aa){
			if($aa =~ /(\d+.*)/){
				$e++;
				if($1 <= $maf_cut){
					$test ++; last;
				}
			}else{
				print "format alert: $aa\n" if($aa ne "" && $aa ne ".");
			}
		}}
	next if ($test == 0 && $e>0);
	@ref = split "", $ref; @alt = split "", $alt;
	undef $n; $n = $#ref + 1 if $#ref >= $#alt; $n = $#alt + 1 if $#ref < $#alt;
	$stt = $pos -1; $end = $stt + $n;
	print O "$chr\t$stt\t$end\ttmp$i\t.\t.\n";
	$see{"tmp$i"} = $tmp;
}
close IN;
close O || die;
system "sort -k1,1 -k2,2n $dir/$case\_tmp.bed > $dir/$case\_tmp.sorted.bed";

open I, $genelist_file;
while(<I>){
	chomp; @t = split /\t/, $_; $seed{$t[3]}=1;
}
close I || die;

open O2, ">$dir/$case\_variants_to_use_MAF$maf_cut.vcf";
undef %include; undef %printed; 
open I, "bedtools intersect -wao -a $dir/$case\_tmp.sorted.bed -b $genelist_file -sorted |";
while(<I>){
	chomp;
($chr1, $stt1, $end1, $ti, $chr2, $stt2, $end2, $g) = split /\t/;
	$include{$ti}=1;
	if(!exists $printed{$see{$ti}}){
		print O2 "$see{$ti}\n";  # any variant in the seed gene region is included
			$printed{$see{$ti}}=1;
	}
}
close I;

undef %exclude;
open I, "bedtools intersect -wao -a $dir/$case\_tmp.sorted.bed -b $pc_gene_file -sorted |";
while(<I>){
	chomp;
($chr1, $stt1, $end1, $ti, $chr2, $stt2, $end2, $g) = split /\t/;
	next if exists $seed{$g};	
	if(!exists $include{$ti}){ # only exclude those not located in genelist but in others; if overlap keep
		$exclude{$ti}=1;
	}
}
close I;
undef %printed;

close O2;
system "rm $dir/$case\_tmp.bed";

# from VEP subset, extract PA variants in genelist and MAF <= 0.05 
undef %see1; undef %s1;
open I, "$dir/$case\_variants_to_use_MAF$maf_cut.vcf";
while(<I>){
	chomp; $tmp=$_;
	next if $tmp =~ /^#/;
	($chr, $pos, $id, $ref, $alt, $gq, $cla, $infos) = split /\t/;
	next if $infos eq "."; # dump those with no transcript annotation (intergenic?)
		@info = split ",", $infos;
	for $in(@info){
		next if $in !~ /ENST/; # use Ensembl transcripts only; may include refseq on your own
			@anno = split /\|/, $in; 
		@tm = split "&", $anno[1];
		for $tm(@tm){
			# print "non-PA or unknown term: $tm ".$tmp."\n" if (!exists $all_terms{$tm});
			if(exists $pa_terms{$tm}){
				if(exists $seed{$anno[3]}){ # use genelist PA terms
					$see1{"$chr\t$pos\t$ref"}{"$alt"}=$tmp;
					$s1{"$chr\t$pos\t$ref\t$alt"}=1;next;			
				}
			}
		}
	}
}
close I || die;

$s1 = scalar keys %s1; print "$case SEED genelist cPA (confidently Protein Altering): $s1\n";

open O1, ">$dir/$case\_inSEED_cPA_MAF$maf_cut.vcf";
for $var(sort keys %see1){
	for $alt(keys %{$see1{$var}}){
		print O1 "$see1{$var}{$alt}\n";
	}
}
close O1 || die;
system "rm $dir/$case\_variants_to_use_MAF$maf_cut.vcf";

