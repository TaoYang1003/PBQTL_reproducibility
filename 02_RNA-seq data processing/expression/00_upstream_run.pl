#!/usr/bin/perl
use threads;
# use feature 'say';
use Thread::Queue;
use Thread::Semaphore;
use List::Util qw/min/;
use strict;
use Getopt::Long;
use warnings;

### command: nohup perl /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/00_upstream_run.pl --output /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new --info /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/meta_info.txt --gtx no > /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/LDM_new/STAR.log 2>&1 &

# Terminal variales
my $in_dir;
my $out_dir;
my $gtx;
my $info;

GetOptions(
    "output=s"   => \$out_dir,  # 期望输出文件名
    "info=s"     => \$info,
    "gtx=s"     => \$gtx,
    );

# global variables
my $cpu = 8;
my $num_threads = 3;
# my $out_dir = "/disk191_2/yupf/GUT_RNA";
# my $in_dir = "/disk191_2/1_PUBLIC/RNA_seq";
mkdir $out_dir unless -e $out_dir;
my $OutDir_QC = "$out_dir/00_QC";
my $OutDir_MP = "$out_dir/01_MAPPING";
my $OutDir_SB = "$out_dir/02_SORTEDBAM";
my $OutDir_EX = "$out_dir/03_EXPRESSION";
my $OutDir_SC = "$out_dir/04_SNPCALLING";
my $Check = "$out_dir/CHECK";
my $Log = "$out_dir/LOG";
my $EX_gtf = "$out_dir/03_EXPRESSION/gtf";
my $EX_stringtie= "$out_dir/03_EXPRESSION/stringtie";
my $EX_featurecount= "$out_dir/03_EXPRESSION/featurecount";

mkdir $OutDir_QC unless -e $OutDir_QC;
mkdir $OutDir_MP unless -e $OutDir_MP;
mkdir $OutDir_SB unless -e $OutDir_SB;
mkdir $OutDir_EX unless -e $OutDir_EX;
mkdir $OutDir_SC unless -e $OutDir_SC;
mkdir $Check unless -e $Check;
mkdir $Log unless -e $Log;
mkdir $EX_gtf unless -e $EX_gtf;
mkdir $EX_stringtie unless -e $EX_stringtie;
mkdir $EX_featurecount unless -e $EX_featurecount;

open INFO, $info;

my @ind;

while(<INFO>){
  unless(/^Run/){
    my @array = split;
    my $name = $array[0]; #run
    my $singleOrPaired=$array[2];
    my $file = $array[3]; #filename.fastq
    unless(-e "$OutDir_SB/$name"."_STARAligned.sortedByCoord.out.bam"){
      my $in_dir = $array[-1];
      my %ind_param = (
        "Name" => $name,
        "Path" => $in_dir,
        "File" => $file,
        "Out" => $out_dir,
        "SinglePaired" => $singleOrPaired,
        "gtx"=> $gtx,
        );
        push @ind, \%ind_param;
      }
    }
  }

close INFO;

#### multi-threads
my $finished_threads = Thread::Queue->new;
my $semaphore = Thread::Semaphore->new($num_threads);

for my $task (0..$#ind) { # @ind是线程池中的候选向量
  $semaphore->down;  # wait for permission to launch a thread

  # create a new thread in scalar context
  threads->new({ scalar => 1 }, sub {
    my $result = runSeqProc($ind[$task]);                # runSeqProc是我们自己定义的工作函数 run actual task
    $finished_threads->enqueue(threads->tid);      # report as joinable "in a second"
    $semaphore->up;                                # allow another thread to be launched
    return $result;
  });

  # maybe join some threads
  while (defined( my $thr_id = $finished_threads->dequeue_nb )) {
    join_thread($thr_id);
  }
}

# wait for all threads to be finished, by "down"ing the semaphore:
$semaphore->down for 1..$num_threads;
# end the finished thread ID queue:
$finished_threads->enqueue(undef);

# join any threads that are left:
while (defined( my $thr_id = $finished_threads->dequeue )) {
  join_thread($thr_id);
}

sub join_thread {
  my ($tid) = @_;
  my $thr = threads->object($tid);
  my $result = $thr->join;
}

sub runSeqProc{
  my $param = shift;
  my %param = %{$param};

  # system "python RNA-seq_upstream.py -n ".$param{"Name"}." -p ".$param{"Path"}." -f ".$param{"File"}." -o ".$param{"Out"}." -s ".$param{"SinglePaired"}." > ".$param{"Out"}."/LOG/".$param{"Name"}.".log 2>&1";
  system "python /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/00_RNAupstream.py --name ".$param{"Name"}." --path ".$param{"Path"}." --file ".$param{"File"}." --outdir ".$param{"Out"}." --singleparied ".$param{"SinglePaired"}." --gtx ".$param{"gtx"}." --indvcf /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/1_VCF/".$param{"Name"}.".vcf";
  print "Command: python /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/00_RNAupstream.py --name ".$param{"Name"}." --path ".$param{"Path"}." --file ".$param{"File"}." --outdir ".$param{"Out"}." --singleparied ".$param{"SinglePaired"}." --gtx ".$param{"gtx"}." --indvcf /disk191_5/AnalysisPipline/Pig/3_RNAseq/Linquan/1_VCF/".$param{"Name"}.".vcf\n";
}