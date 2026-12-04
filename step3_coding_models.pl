#! /use/bin/perl
# copyright: J Chen

# find candidates using coding models: hom (homozygous), com-het (compound heterozygous), all denovo 
# Haploinsufficiency factor not considered here; you may include it by modifying the score of heterozygous variants happening in haploinsufficient genes
# using PA (protein-altering) variants
# case: patient

# sequence: first annotate whether hom/hemi, then comphet, then denovo (if denovo is hemizygous/homozygous, it'll not be marked as denovo but as hemi/hom)


$maf_cut = 0.05;
$revel_file = "supporting_info/subset_REVEL.txt";

# define samples
$case = "eg";
$dir = "example";
$gender = $ARGV[0]; # F or M; used M in all CAGI challenge cases (FP expected)

@use_chr = qw(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM);
map{$use_chr{$_}=1}@use_chr;

#CHROM  POS     REF     ALT     REVEL
open I, $revel_file;
while(<I>){
	next if $_ =~ /^#/;
	chomp; ($chr, $pos, $ref, $alt, $revel) = split /\t/;
	$var2score{"$chr\t$pos\t$ref"}{$alt}=$revel;
}
#close I || die;

# define PA consequences to use
$pa_terms{"transcript_ablation"}=1; $pa_terms{"splice_acceptor_variant"}=1; $pa_terms{"splice_donor_variant"}=1;
$pa_terms{"stop_gained"}=1; $pa_terms{"stop_lost"}=1; $pa_terms{"frameshift_variant"}=1;
$pa_terms{"start_lost"}=1; $pa_terms{"transcript_amplification"}=1;  $pa_terms{"inframe_insertion"}=1;
$pa_terms{"inframe_deletion"}=1; $pa_terms{"missense_variant"}=1; $pa_terms{"protein_altering_variant"}=1;
$pa_terms{"incomplete_terminal_codon_variant"}=1;
$pa_terms{"coding_sequence_variant"}=1;
map{$all_terms{$_}=1}(keys %pa_terms); 
$all_terms{"stop_retained_variant"}=1; 

# I. inheritance models by sub-routines
sub get_chrX{
	my ($input) = @_; my %res;
	foreach $line(@$input){
		next if $line !~ /^chrX/; chomp $line;
		($chr, $pos, $id, $ref, $alt, $gq, $cla) = split /\t/, $line;
		$res{"$chr\t$pos\t$ref"}{$alt}=$cla;
	}
	return %res;
}
sub get_chrN{
	my ($input) = @_; my %res;
	foreach $line(@$input){
		next if $line =~ /^chrX/; chomp $line;
		($chr, $pos, $id, $ref, $alt, $gq, $cla) = split /\t/, $line;
		$res{"$chr\t$pos\t$ref"}{$alt}=$cla;
	}
	return %res;
}
sub get_var2gq{
	my ($input) = @_; my %res;
	foreach $line(@$input){
		chomp $line;
		($chr, $pos, $id, $ref, $alt, $gq, $cla) = split /\t/, $line;
		$res{"$chr\t$pos\t$ref\t$alt"}=$gq;
	}
	return %res;
}

sub get_comphetX{ # theoretically, this will get nothing for a male case because filtered out "Homo"
	my ($input) = @_; my %gene2var; my %res;
	foreach $line(@$input){
		next if $line !~ /^chrX/;chomp $line;
		($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $line; @tmp = split /\|/, $info;
		next if $cla =~ "Homo";
		@terms  = keys %pa_terms;
		for $i(0 .. $#tmp){
			if($tmp[$i] =~ /HIGH|MODERATE|MODIFIER|LOW/){
				$k = $i-1;$j = $i+1;
				for $te(@terms){
					if($tmp[$k] =~ /$te/){
						$gene2var{$tmp[$j]}{"$chr\t$pos\t$ref\t$alt"}=1;
						last;
					}}		
			}}}
	for $g(keys %gene2var){
		@v = sort(keys %{$gene2var{$g}}); $n = scalar @v; next if $n < 2;
		for $x(0 .. ($n-2)){
			for $y(($x+1) .. ($n-1)){
				$res{$g}{$v[$x].";".$v[$y]}=1;
			}}
	}       
	return %res;
}

sub get_comphetN{
	my ($input) = @_; my %gene2var; my %res;
	foreach $line(@$input){
		next if $line =~ /^chrX/;chomp $line;
		($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $line; @tmp = split /\|/, $info;
		next if $cla =~ "Homo";
		@terms  = keys %pa_terms;      
		for $i(0 .. $#tmp){
			if($tmp[$i] =~ /HIGH|MODERATE|MODIFIER|LOW/){
				$k = $i-1;$j = $i+1;
				for $te(@terms){
					if($tmp[$k] =~ /$te/){
						$gene2var{$tmp[$j]}{"$chr\t$pos\t$ref\t$alt"}=1;
						last;
					}}			
			}}}
	for $g(keys %gene2var){
		@v = sort(keys %{$gene2var{$g}}); $n = scalar @v; next if $n < 2;
		for $x(0 .. ($n-2)){
			for $y(($x+1) .. ($n-1)){
				$res{$g}{$v[$x].";".$v[$y]}=1;
			}}}
	return %res;
}

sub get_het{ # get any het variants
	my ($input) = @_; my %gene2var;
	foreach $line(@$input){
#next if $line =~ /^chrX/;
		chomp $line;undef $tag;
		($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $line; @tmp = split /\|/, $info;
		if($cla =~ "Homo"){
			next unless ($chr =~ /X/ && $gender eq "M"); # keep hemi ones
		} # presumably Homo have been taken care of when selecting Hom candidates
		@terms  = keys %pa_terms;
		for $i(0 .. $#tmp){
			if($tmp[$i] =~ /HIGH|MODERATE|MODIFIER|LOW/){
				$j = $i+1; $k = $i-1;
				for $te(@terms){
					if($tmp[$k] =~ /$te/){
							$gene2var{$tmp[$j]}{"$chr\t$pos\t$ref\t$alt"}=1;
						last;					
					}}			
			}}}
	return %gene2var;
}

sub get_var2gene{
	my ($input) = @_; my %var2gene;
	foreach $line(@$input){
		chomp $line;		
		($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $line; @tmp = split /\|/, $info;
		@terms  = keys %pa_terms;
		for $i(0 .. $#tmp){
			if($tmp[$i] =~ /HIGH|MODERATE|MODIFIER|LOW/){
				$k = $i-1;$j = $i+1; 
				for $te(@terms){
					if($tmp[$k] =~ /$te/){
						$var2gene{"$chr\t$pos\t$ref\t$alt"}{$tmp[$j]}{$te}=1;
						last;
					}}		
			}}}
	return %var2gene;
}


# II. read in and classify based on inheritance model
open I, "$dir/$case\_inSEED_cPA_MAF0.05.vcf"; @input_a=<I>;close I || die;
my %output_variants;
## 1st possible: chrX variant, a is hemi/homo
%chrx_a = &get_chrX(\@input_a); 
undef %chrx_b; undef %chrx_c; 
%comphetx_a = &get_comphetX(\@input_a); 
undef %comphetx_b; undef %comphetx_c;
my %res_chrx;
for $loc(keys %chrx_a){
	for $alt(keys %{$chrx_a{$loc}}){
		if($gender eq "M"){
			next if exists $chrx_c{$loc}{$alt};  # make sure not exists in dad
				next if $chrx_b{$loc}{$alt} =~ /Hom/; # make sure not homo in mom
					$res_chrx{$loc}{$alt}="chrX_hemi";
					$output_variants{$loc}{$alt}="chrX_hemi";
		}else{ # female
			next if $chrx_b{$loc}{$alt} =~ /Homo/; next if exists $chrx_c{$loc}{$alt};
			next if $chrx_a{$loc}{$alt} !~ /Homo/;
			$res_chrx{$loc}{$alt}="chrX_hom-denovo";
			$output_variants{$loc}{$alt}="chrX_hom-denovo";
		}
	}
}

## 2nd possible: (1) a homo, while b/c/d not; (2) a comp het, while b/c/d not
%chrn_a = &get_chrN(\@input_a); %chrn_b = &get_chrN(\@input_b); %chrn_c = &get_chrN(\@input_c); 
%comphetn_a = &get_comphetN(\@input_a); %comphetn_b = &get_comphetN(\@input_b); %comphetn_c = &get_comphetN(\@input_c);
my %res_chrn;
for $loc(keys %chrn_a){
	for $alt(keys %{$chrn_a{$loc}}){
		next if $chrn_a{$loc}{$alt} !~ /Hom/;  # homo in patient
		next if $chrn_b{$loc}{$alt} =~ /Hom/; 
		next if $chrn_c{$loc}{$alt} =~ /Hom/; # not hom in parents
		$res_chrn{$loc}{$alt}="chrN_hom"; 
		$output_variants{$loc}{$alt}="chrN_hom";	
	}}
for $g(keys %comphetn_a){
	for $p(keys %{$comphetn_a{$g}}){
		next if exists $comphetn_b{$g}{$p}; 
		next if exists $comphetn_c{$g}{$p}; # not com het in parents
			($v1, $v2)=split ";", $p; ($chr1, $pos1, $ref1, $alt1) = split /\t/, $v1; ($chr2, $pos2, $ref2, $alt2) = split /\t/, $v2; $loc1="$chr1\t$pos1\t$ref1"; $loc2="$chr2\t$pos2\t$ref2";
		next if $chrn_b{$loc1}{$alt1} =~ /Hom/; next if $chrn_b{$loc2}{$alt2} =~ /Hom/;
		next if $chrn_c{$loc1}{$alt1} =~ /Hom/; next if $chrn_c{$loc2}{$alt2} =~ /Hom/;
		$res_chrn{$loc1}{$alt1}="chrN_comphet"; #print "chrN comphet:$loc1\t$alt1\n";
		$res_chrn{$loc2}{$alt2}="chrN_comphet"; #print "chrN comphet:$loc2\t$alt2\n";
		if(exists $chrn_b{$loc1}{$alt1}){
			$exist1 = "var-in-mother";
		}else{
			$exist1 = "var-not-in-mother";
		}
		if(exists $chrn_b{$loc2}{$alt2}){
			$exist2 = "var-in-mother";
		}else{          
			$exist2 = "var-not-in-mother";
		}
		if(exists $chrn_c{$loc1}{$alt1}){
			$exist3 = "var-in-father";
		}else{
			$exist3 = "var-not-in-father";
		}
		if(exists $chrn_c{$loc2}{$alt2}){
			$exist4 = "var-in-father";
		}else{
			$exist4 = "var-not-in-father";
		}
		$output_variants{$loc1}{$alt1}="chrN_comphet_or_sameAllel in pair $chr1-$pos1-$ref1-$alt1&$chr2-$pos2-$ref2-$alt2";
		$output_variants{$loc2}{$alt2}="chrN_comphet_or_sameAllel in pair $chr1-$pos1-$ref1-$alt1&$chr2-$pos2-$ref2-$alt2";
	}
}

## 3rd possible: in chrN or chrX: one denovo heterozygous (because: all homo regardless of denovo-ness included in 2nd possibility) # if male, the denovo-chrX het should have been treated as Hemi in 1st possibility
# with no family data, here every het is assumed to be denovo
%het_a = &get_het(\@input_a); # $het_a{gene}{chr\tpos\talt}
for $g(keys %het_a){
	for $v(keys %{$het_a{$g}}){
		($chr, $pos, $ref, $alt) = split /\t/, $v;
		$loc="$chr\t$pos\t$ref";
		next if exists $chrn_b{$loc}{$alt}; next if exists $chrx_b{$loc}{$alt};
		next if exists $chrn_c{$loc}{$alt}; next if exists $chrx_c{$loc}{$alt}; # not in parents
		if($chr =~ /X/){
			next if exists $res_chrx{$loc}{$alt};
			$res_chrx{$loc}{$alt}="denovo-chrX";
			$output_variants{$loc}{$alt}="denovo-chrX";		
		}else{
next if exists $res_chrn{$loc}{$alt};
			$res_chrn{$loc}{$alt}="denovo-chrN";
			$output_variants{$loc}{$alt}="denovo-chrN";		
		}
	}
}

# III. output all
open II, "$dir/$case\_vep_anno.vcf";
while(<II>){
	chomp; $tmp = $_;
	if($tmp =~ /^##INFO=/){
		@tt2 = split /\|/, $tmp;
		for $j(0 .. $#tt2){
			$n_maf1 = $j if $tt2[$j] eq "AF";
		}
	}
	next if $tmp =~ /^#/;
	($chr, $pos, $id, $ref, $alt, $gq, $cla, $info) = split /\t/, $tmp;
	@tt = split /;/, $info; $fil = $tt[0];
	@info = split ",", $info;
	@anno = split /\|/, $info[0];
	$var2fil{"$chr\t$pos\t$ref\t$alt"} = $fil;
	$var2maf{"$chr\t$pos\t$ref\t$alt"}="$anno[$n_maf1]"; # ;$anno[$n_maf2]";
	$var2id{"$chr\t$pos\t$ref\t$alt"}=$id;
}
close II;

open T, "$dir/$case\_inSEED_cPA_MAF0.05.vcf";
while(<T>){
	chomp;
	($chr, $pos, $rs, $ref, $alt) = split /\t/;
	$see_pa{"$chr\t$pos\t$ref\t$alt"}=1;
}
close T || die;

%var2gene = &get_var2gene(\@input_a);
%var2gq = &get_var2gq(\@input_a);
open O3, ">$dir/$case\_candidate_variants_inSEED_cPA_MAF$maf_cut.txt";
print O3 "#Type\tCHR\tPOS\tREF\tALT\tID\tGQ\tFILTER\tMAF(1000G)\tGENEs\tIMPACT\tREVEL\n";
for $loc(sort keys %output_variants){
	for $alt(keys %{$output_variants{$loc}}){
		$v = "$loc\t$alt";
		@genes = keys %{$var2gene{$v}}; $genes = join ";", @genes;
		undef %impact; undef @impact; undef $impacts;
		for $g(@genes){
			for $im(keys %{$var2gene{$v}{$g}}){
				$impact{$im}=1;
			}}
		$impacts = join ";", keys %impact;
		if($output_variants{$loc}{$alt} =~ /chrX|hom|denovo/){
			print O3 "$output_variants{$loc}{$alt}\t$loc\t$alt\t$var2id{$v}\t$var2gq{$v}\t$var2fil{$v}\t$var2maf{$v}\t$genes\t$impacts\t$var2score{$loc}{$alt}\n" if exists $see_pa{$v};
		}else{
			$output_variants{$loc}{$alt} =~ /het.*in pair (.*)&(.*)/;
			($chr1, $pos1, $ref1, $alt1)=split "-", $1; ($chr2, $pos2, $ref2, $alt2)=split "-", $2;
			$loc1 = "$chr1\t$pos1\t$ref1"; $loc2 = "$chr2\t$pos2\t$ref2";
			print O3 "$output_variants{$loc}{$alt}\t$loc\t$alt\t$var2id{$v}\t$var2gq{$v}\t$var2fil{$v}\t$var2maf{$v}\t$genes\t$impacts\t$var2score{$loc}{$alt}\n";	
		}
	}
}
close O3 || die;


