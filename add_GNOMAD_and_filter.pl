#! /use/bin/perl
# copyright: J Chen

$maf_cut = pop @ARGV;
$eth = pop @ARGV;
@in_file = @ARGV; # the file to anno

$maf_file = "supporting_info/subset_GNOMAD_variant_maf.txt"; 

# 1. read in the file for further annotation
# %see_var
for $in_file(@in_file){
print "$in_file\n";
	open IN, $in_file || die; #hg38
undef $chr_id; undef $pos_id;undef $ref_id;undef $alt_id;undef $maf_id;
		while(<IN>){
			chomp;
			@tmp = split /\t/; $line=$_;
			if($line =~ /CHR.*REF/){ # title
				for $i(0 .. $#tmp){
					$chr_id = $i if $tmp[$i] =~ /CHR/;
					$pos_id = $i if $tmp[$i] =~ /POS/;
					$ref_id = $i if $tmp[$i] =~ /REF/;
					$alt_id = $i if $tmp[$i] =~ /ALT/;
					$maf_id = $i if $tmp[$i] =~ /MAF/;
				}
				$maf = $tmp[$maf_id]; 
				if($eth ne "NA"){
					$maf =~ s/\)$/;GNOMAD-AF;GNOMAD-$eth\)/;
				}else{
					$maf =~ s/\)$/;GNOMAD-AF\)/;
				}
				$tmp[$maf_id] = $maf;
				$infile2mafid{$in_file}= $maf_id;
				$infile2title{$in_file}= join "\t", @tmp;
			}else{
				next if $line =~ /^#/;
				$chr = $tmp[$chr_id]; $pos = $tmp[$pos_id];
				$ref = $tmp[$ref_id];$alt = $tmp[$alt_id];
				$maf = $tmp[$maf_id];
				$var = "$chr\_$pos\_$ref\_$alt";
				$see_var{$var} = 1;
				$var2line{$in_file}{$var} = $line;
				$var2maf{$var} = $maf;
			}
		}
	close IN || die;
}

# 2. read in maf and mark variants with MAF > $maf_cut

print "read in GNOMAD...\n";
open IN, $maf_file; #hg19
while(<IN>){
	chomp;
	next if $_ =~ /^#/;
	($chr, $pos, $id, $ref, $alt, $af, $af_afr, $af_amr, $af_asj, $af_eas, $af_fin, $as_nfe, $af_oth) = split /\t/;
	#$var_hg19 = "$chr\_$pos\_$ref\_$alt";
	#$var = $hg19_hg38{$var_hg19};
	$var = "chr$chr\_$pos\_$ref\_$alt";
	next if !exists $see_var{$var};
	$use_af0 = $af; $use_af = "NA";
	$use_af = $af_afr if $eth eq "AFR";
	$use_af = $af_amr if $eth eq "AMR";
	$use_af = $af_asj if $eth eq "ASJ";
	$use_af = $af_eas if $eth eq "EAS";
	$use_af = $af_fin if $eth eq "FIN";
	$use_af = $af_nfe if $eth eq "NFE";
	$use_af = $af_oth if $eth eq "OTH";
	$var2maf_g{$var} = $use_af0;
	if($eth ne "NA"){
		$var2maf_g{$var} = $var2maf_g{$var}.";$use_af";
	}
}
close IN || die;

for $var(keys %var2maf){
	$maf = $var2maf{$var}.";$var2maf_g{$var}";
	$maf =~ s/&/;/g;
	@af = split ";", $maf;
	$i = 0;
	for $af(@af){
		if($af =~ /\d+.*/){
			if($af > $maf_cut){
				$i++;
			}
		}
	}
	$mark_var{$var}=1 if $i>=1;
}

for $in_file(@in_file){
print "add GNOMAD to $in_file...\n";
	open O, ">$in_file\_furtherAnno.txt";
	print O "## further filtering criterias: any MAF if exists should <=$maf_cut\n";
	print O "$infile2title{$in_file}\n";
	$maf_id = $infile2mafid{$in_file};
	for $var(sort keys %{$var2line{$in_file}}){
		next if $mark_var{$var}==1;
		@tmp = split /\t/, $var2line{$in_file}{$var};
		$tmp[$maf_id] = $var2maf{$var}.";$var2maf_g{$var}";
		$line = join "\t", @tmp;
			print O "$line\n";
	}
	close O || die;
}

