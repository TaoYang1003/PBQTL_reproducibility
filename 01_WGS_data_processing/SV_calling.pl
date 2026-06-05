
$precess="impute_2-4";

@bams=("SHXX_893", "SHXX_1047", "SHXX_XH_2259");
my %bam_vcfs = (
    "SHXX_893" => "/disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/0_batch2/2_glimpse_concat/4_concat_autosome/bam_list.txt/bam_list.txt.lcwgs.imputed.vcf.gz",
    "SHXX_1047" => "/disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/1_batch_p11/2_glimpse_concat/4_concat_autosome/bam_list.txt/SHXX_1053.lcwgs.imputed.vcf.gz",
    "SHXX_XH_2259" => "/disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/2_batch_2259/2_glimpse_concat/4_concat_autosome/bam_list.txt/bam_list.txt.lcwgs.imputed.vcf.gz"
);
@chrs=("chr","chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chrX","chrY");

$dir_bam="/disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/3_wgs_sv_snp/pipeline";
$dir_work="/disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/3_wgs_sv_snp";
$dir_pharp4="/disk228/wz/9_svGwasImpute_wz/3_lab_ref/1_pharp4_rmDup";

$dir_pharp4_noChr=$dir_work."/1_pharp4_rmDup_noChr";
$dir_maf01=$dir_work."/2_bam_maf01/";
$dir_maf01_chr=$dir_work."/2_bam_maf01_chr/";
$dir_geno="$dir_work/3_genoConform";
$dir_geno_impute="$dir_work/4_genoImpute";
$dir_log=$dir_work."/0_log";

mkdir "$dir_log" unless -e "$dir_log";
mkdir "$dir_pharp4_noChr" unless -e "$dir_pharp4_noChr";
mkdir "$dir_maf01" unless -e "$dir_maf01";
mkdir "$dir_maf01_chr" unless -e "$dir_maf01_chr";
mkdir "$dir_geno" unless -e "$dir_geno";
mkdir "$dir_geno_impute" unless -e "$dir_geno_impute";

$file_cmd_log=$dir_log."/1_cmd_$precess.log.txt";
open(DDD,">$file_cmd_log") or die "cannot open DDD";


##1-pharp4.sv.snp match chr without chr; and add vID

for($k=1;$k<=18;$k++){
  $chr=$chrs[$k];
  $pharp4=$dir_pharp4."/pharp4.6449.sv.snp.Merged.$chr.phased.rename.rmDup.vcf.gz";
  $pharp4_noChr="$dir_pharp4_noChr/pharp4.6449.sv.snp.Merged.$chr.noChr.phased.rename.rmDup.vID.vcf.gz";

  if(-e $pharp4_noChr && -e "$pharp4_noChr.tbi"){
      print "Skip $chr, already exists\n";
      next;
  }

  $vID="%CHROM\\_%POS\\";
  $cmd0_phar4="bcftools annotate --set-id '$vID' --rename-chrs /disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/3_wgs_sv_snp/chr_map.txt $pharp4 --threads 5 -Oz -o $pharp4_noChr && tabix $pharp4_noChr";

  system($cmd0_phar4);
  print $cmd0_phar4."\n";
  print DDD $cmd0_phar4."\n";
}
##2-qc for bam vcf

foreach my $bam (@bams) {
    $geno_bam=$bam_vcfs{$bam};
    $geno_bam_maf01_info80=$dir_maf01."$bam.lcwgs.imputed.maf01.info80.vcf.gz";
    
    if(-e $geno_bam_maf01_info80){
        print "QC exists skip $bam\n";
    } else {
        $cmd1_qc="bcftools view -i 'MAF > 0.01' --threads 10 $geno_bam | bcftools filter -e 'INFO < 0.8' --threads 10 -Oz -o $geno_bam_maf01_info80 && tabix $geno_bam_maf01_info80";

        system($cmd1_qc);
        print $cmd1_qc."\n";
        print DDD $cmd1_qc."\n";
    }

    ##split to chr
    for($j=1;$j<=18;$j++){
	   $chr=$chrs[$j];
     $geno_bam_chr=$dir_maf01_chr."$bam.lcwgs.imputed.maf01.info80.$chr.vcf.gz";

     $geno_bam_chr_conform=$dir_geno."/$bam.lcwgs.imputed.maf01.info80.$chr.conform";
     $geno_bam_chr_gz_conform=$dir_geno."/$bam.lcwgs.imputed.maf01.info80.$chr.conform.vcf.gz";
     $pharp4_noChr="$dir_pharp4_noChr/pharp4.6449.sv.snp.Merged.$chr.noChr.phased.rename.rmDup.vID.vcf.gz";

     $geno_impute=$dir_geno_impute."/$bam.lcwgs.imputed.maf01.info80.$chr.conform.impute";
     $geno_impute_gz=$dir_geno_impute."/$bam.lcwgs.imputed.maf01.info80.$chr.conform.impute.vcf.gz";
    
    if(-e $geno_impute_gz){
        print "ALL DONE skip $bam $chr\n";
        next;
    }
     $cmd2_split="bcftools view -r $chr $geno_bam_maf01_info80 --threads 5 | bcftools annotate --rename-chrs /disk191_1/1_PUBLIC/AnalysisPipline/Pig/2025_SHXX_yemeilin/WGS/3_wgs_sv_snp/chr_map.txt -Oz -o $geno_bam_chr && tabix $geno_bam_chr";
     $cmd3_conform=" java -jar /disk191/zz/software/conform-gt.jar ref=$pharp4_noChr gt=$geno_bam_chr strict=false match=POS chrom=$j  out=$geno_bam_chr_conform && tabix $geno_bam_chr_gz_conform";
     $cmd4_impute="java -Xmx512000m -jar /disk191_3/AnalysisPipline/Software/beagle.22Jul22.46e.jar   gt=$geno_bam_chr_gz_conform   ref=$pharp4_noChr   nthreads=20   out=$geno_impute  && tabix $geno_impute_gz";

     
     system($cmd2_split);
     print $cmd2_split."\n";
     print DDD $cmd2_split."\n";

     system($cmd3_conform);
     print $cmd3_conform."\n";
     print DDD $cmd3_conform."\n";

     system($cmd4_impute);
     print $cmd4_impute."\n";
     print DDD $cmd4_impute."\n";


    }

}

print "All chr imutation finished.\n";
print DDD "All chr imutation finished.\n";


close(DDD);

