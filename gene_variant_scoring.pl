# objective: score each variant based on GQ/MAF/IMPACT(+ DELETERIOUS)/Phenotype
# score each gene based on events of hom/denovo/comphet

$mode = $ARGV[0]; 
$dir = $ARGV[1];
$proband = $ARGV[2];
$in_file = $ARGV[3]; # the file to anno
$dis = $ARGV[4];
$out_file = $in_file."_scored_for_$dis.txt"; # output
$pheno_score_file="supporting_info/$dis\_gene_symbol_scores.txt";

open I, $pheno_score_file;
while(<I>){
	chomp; ($gn, $s) = split /\t/;
	$gn2pheno{$gn}=$s;
}
close I || die;

### read in and variant scoring
#"#Type CHR POS REF ALT ID GQ FILTER MAF(1000G;GNOMAD;GNOMAD-$eth) GENEs IMPACT REVEL\n";
open I, $in_file;
$t=<I>; $t=<I>;
while(<I>){
	chomp; $line=$_;
	($tp, $chr, $pos, $ref, $alt, $id, $gq, $fil, $mafs, $genes, $impact, $revel) = split /\t/;
	$var="$chr-$pos-$ref-$alt"; $mafs =~ s/&/;/g;
	@mafs = sort(split ";", $mafs); $max_maf = $mafs[$#mafs];
	@genes = split ";", $genes;
	for $gn(@genes){
		undef $pheno; undef $del; undef $rare; undef $qual;
		$pheno =  $gn2pheno{$gn};
		$qual = 1; $qual = ($gq-20)/20 if $gq<20;
		$del=0.25 if $impact =~ /missense|inframe/; $del=0.5 if $impact =~ /frameshift/;
		$del+= $revel/2;
		$rare = (0.01 - $max_maf)/0.05;
		$var_score{$gn}{$var} = log((exp($qual + $rare) + exp($del + $rare) + exp($pheno + $rare))/3);
		$var_line{$var}=$line; 
		$var_type{"hom"}{$var} = $tp if $tp =~ /_hom/;
		$var_type{"hemi"}{$var} = $tp if $tp =~ /_hemi/;
		$var_type{"denovo"}{$var} = $tp if $tp =~ /denovo/;
		$var_type{"comhet"}{$var} = $tp if $tp =~ /com.*het/;
#print "$var\t$gn\t$var_score{$gn}{$var}\n";
	}
}
close I || die;

# calculate gene score based on modes (singleGene) and events
# hom/hemi/denovo/comhet

if($mode eq "singleGene"){
	for $gn(keys %var_score){
		$e_id=0; undef @test1; undef @test2; undef @test3;
		for $var(keys %{$var_score{$gn}}){
			if(exists $var_type{"hom"}{$var}){
				$e_id++;
				$gn_scores{$gn}{$e_id} = $var_score{$gn}{$var};
				$gn_events{$gn}{$e_id} = "hom: $var";
#print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";			
				next;
			}
			if(exists $var_type{"hemi"}{$var}){
				$e_id++;
				$gn_scores{$gn}{$e_id} = $var_score{$gn}{$var};
				$gn_events{$gn}{$e_id} = "hemi: $var";
#print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";                   
				next;
			}
			push @test1,$var if exists $var_type{"denovo"}{$var};
			push @test2,$var if exists $var_type{"comhet"}{$var};
		}
		for $i(0 .. $#test1){
			$var1 = $test1[$i]; $e_id++;
			$gn_scores{$gn}{$e_id} = $var_score{$gn}{$var1}/2; # use it alone
				$gn_events{$gn}{$e_id} = "Denovo single-var: $var1";
#		print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";		
			for $j(($i+1) .. $#test1){
				$var2 = $test1[$j];
				next if $var1 eq $var2;
				$e_id++;
				@tmp_scores = sort ($var_score{$gn}{$var1}, $var_score{$gn}{$var2});
				$gn_scores{$gn}{$e_id} = ($tmp_scores[0] + $tmp_scores[1])/2; # # if real comhet should be divided by 2; for stringent versions this score was divided by 3
				$gn_events{$gn}{$e_id} = "comhet or sameAllel: $var1 + $var2";
#			print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";
			}
		}
		for $var1(@test1){
			for $var2(@test2){
				next if $var1 eq $var2;
				$e_id++;
				@tmp_scores = sort ($var_score{$gn}{$var1}, $var_score{$gn}{$var2});
				$gn_scores{$gn}{$e_id} = ($tmp_scores[0] + $tmp_scores[1])/2; # # if real comhet should be divided by 2; for stringent versions this score was divided by 3
				$gn_events{$gn}{$e_id} = "comhet: denovo $var1 + comhet $var2";
#			print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";                   
			}}
		for $var2(@test2){
			for $var3(@test2){
				next if $var2 eq $var3;
				$e_id++;
				@tmp_scores = sort ($var_score{$gn}{$var2}, $var_score{$gn}{$var3});
				#$gn_scores{$gn}{$e_id} = ($tmp_scores[0] + $tmp_scores[1])/2;
				$gn_scores{$gn}{$e_id} = ($var_score{$gn}{$var2} + $var_score{$gn}{$var3})/2; # # if real comhet should be divided by 2; for stringent versions this score was divided by 3
				$gn_events{$gn}{$e_id} = "comhet or sameAllel: $var2 + $var3";
#			print "$gn\t$e_id\t$gn_scores{$gn}{$e_id}\t$gn_events{$gn}{$e_id}\n";                   		
			}}
	}

	for $gn(keys %gn_scores){
		@es = sort{$gn_scores{$gn}{$b} <=> $gn_scores{$gn}{$a}}(keys %{$gn_scores{$gn}});
		$e_id = $es[0]; $gn_max_event{$gn} = $gn_events{$gn}{$e_id};
		$gn_max_score{$gn} = $gn_scores{$gn}{$e_id};
	}

	open I, $in_file;
	open O, ">$out_file" || die;
	$t=<I>; print O $t; $t=<I>; chomp $t; print O $t."\tGene_Pheno_Score\tVAR_integrated_score\tGENE_max_score\tGene_max_score_event\n";
	for $gn(sort{$gn_max_score{$b}<=>$gn_max_score{$a}}(keys %gn_max_score)){
		for $var(keys %{$var_score{$gn}}){
			print O $var_line{$var}."\t$gn2pheno{$gn}\t$var_score{$gn}{$var}\t$gn_max_score{$gn}\t$gn_max_event{$gn}\n";
		}
	}
	close I || die;
	close O || die;
}


