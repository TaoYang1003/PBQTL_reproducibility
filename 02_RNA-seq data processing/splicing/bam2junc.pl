#!/usr/bin/env perl
use strict;
use warnings;
use feature 'say';
use threads;
use Thread::Semaphore;
use Thread::Queue;
use Fcntl qw(:flock);
use Getopt::Long;
use File::Basename;
use File::Spec;

# 参数
my $bam_list;
my $help;
my $threads = 10;

GetOptions(
    'bam_list=s' => \$bam_list,
    'threads=i'  => \$threads,
    'help'       => \$help,
) or die "Error in command line arguments\n";

if ($help || !$bam_list) {
    print STDERR <<'USAGE';

Usage:
  perl bam2junc_threaded.pl --bam_list /path/to/bam_list.txt [--threads 10]

Example:
  nohup perl bam2junc_threaded.pl --bam_list /disk211/hanhe/alternative_splicing/Bone/bam_list.txt --threads 10 > bam2junc.master.log 2>&1 &

Description:
  For each BAM in the list, run regtools junctions extract and collect
  resulting .junc files into juncfiles.txt only if creation succeeded.

Options:
  --bam_list    Path to a file containing absolute paths to BAMs, one per line.
  --threads     Number of concurrent threads (default 10).
  --help        Show this message.

USAGE
    exit(0);
}

# 读取 BAM 列表
open my $fh, '<', $bam_list or die "Cannot open bam_list.txt: $!";
chomp(my @bams = <$fh>);
close $fh;

# 输出 juncfiles.txt 路径（放在 bam_list 同目录）
my $dir = dirname($bam_list);
my $juncfiles_path = File::Spec->catfile($dir, 'juncfiles.txt');

# 线程控制
my $semaphore = Thread::Semaphore->new($threads);
my @threads_objs;

sub run_task {
    my ($bamfile) = @_;

    # 释放在 exit 之前由 caller 控制
    my $juncfile = "$bamfile.junc";
    my $logfile  = "$bamfile.junc.log";

    # 如果已经有非空的 junc 文件，跳过重跑（resume）
    if (-s $juncfile) {
        say STDERR "[SKIP] $juncfile already exists and non-empty, adding to list if missing.";
        append_to_junclist_if_missing($juncfile);
        return;
    }

    # 构造命令并重定向输出
    my $cmd = qq{regtools junctions extract -a 8 -m 50 -s XS -M 500000 "$bamfile" -o "$juncfile" > "$logfile" 2>&1};
    my $ret = system($cmd);
    if ($ret != 0) {
        warn "[FAIL] regtools failed for $bamfile (exit code: $ret). See $logfile\n";
        return;
    }

    # 检查生成的 junc 是否有效
    if (-s $juncfile) {
        append_to_junclist_if_missing($juncfile);
        say STDERR "[OK] Generated $juncfile";
    } else {
        warn "[WARN] $juncfile created but empty or missing after running regtools. See $logfile\n";
    }
}
sub append_to_junclist_if_missing {
    my ($juncfile) = @_;

    # 确保 juncfiles.txt 存在
    unless (-e $juncfiles_path) {
        open my $fh_init, '>', $juncfiles_path or die "Cannot create $juncfiles_path: $!";
        close $fh_init;
    }

    open my $out, '+<', $juncfiles_path or die "Cannot open $juncfiles_path: $!";
    flock($out, LOCK_EX) or die "Cannot lock $juncfiles_path: $!";
    seek($out, 0, 0);
    my %seen;
    while (<$out>) {
        chomp;
        $seen{$_} = 1;
    }
    unless ($seen{$juncfile}) {
        seek($out, 0, 2);  # 到末尾
        print $out "$juncfile\n";
    }
    flock($out, LOCK_UN);
    close $out;
}
# 启动 worker 线程
for my $bamfile (@bams) {
    $semaphore->down;  # 获取槽
    my $thr = threads->create(sub {
        eval {
            run_task($bamfile);
        };
        if ($@) {
            warn "[EXCEPTION] Error processing $bamfile : $@\n";
        }
        $semaphore->up;  # 释放槽
    });
    push @threads_objs, $thr;
}

# 等待全部完成
$_->join for @threads_objs;

say STDERR "All tasks done.";

