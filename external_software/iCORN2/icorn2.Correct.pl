#!/usr/bin/env perl
# File: snp.correctString.pl
# Time-stamp: <03-Jul-2009 13:30:59 tdo>
# $Id: $
#
# Copyright (C) 2008 by Pathogene Group, Sanger Center
# Author: Thomas Dan Otto
#
# Description:
#
# tdo 21.01: include read pairs of different length for SNPoMatic


use Data::Dumper;
use strict;
use warnings;
use lib "$ENV{ICORN2_HOME}";
use icornLib;
use POSIX;

my $genomeName = shift;
my $vcfFile    = shift;
my $readRoot   = shift;
my $readRoot1FragmentSize = shift;
my $resultName = shift;

my $minQual    = shift;
if (!defined($resultName)) {
  print "Usage: <genome> <VCFfile - from GATK> <root fastq file> <expected insert size> <Resultname> optional: <minQual default 60>\n";
	exit (-1);
}

if ( ! (-f $genomeName)){
	die " Sorry, genome doesn't exist\n";
}

if (-f $readRoot.".SNPoMATIC_1.fastq.gz" || -f $readRoot.".SNPoMATIC_1.fastq"){
$readRoot .= ".SNPoMATIC";
}
my $has_gz  = (-f $readRoot."_1.fastq.gz" && -f $readRoot."_2.fastq.gz");
my $has_raw = (-f $readRoot."_1.fastq"    && -f $readRoot."_2.fastq");
if ( !$has_gz && !$has_raw ){
	die " Sorry, problem accessing the fastq(.gz) files for root $readRoot\n";
}

# if (!(isdigit($readRoot1FragmentSize)) || $readRoot1FragmentSize <0 || $readRoot1FragmentSize > 20000){
#	die "Please set a better expected inset size.\n";
# }

if (!defined($minQual) || $minQual eq "") {
  $minQual = (defined($ENV{ICORN2_MIN_QUAL}) && $ENV{ICORN2_MIN_QUAL} ne "") ? $ENV{ICORN2_MIN_QUAL} : 60;
}
## Variable for version 2, including the shift and control with SNPoMatic

my $pileupRef = $genomeName.".ref.fa";
my $pileupQry = $genomeName.".qry.fa";


my ($ref_snp,$ref_del,$ref_ins,$ref_coverage)   = icornLib::getVCF($vcfFile,$minQual);

#get reference fasta
my $ref_str                   = icornLib::getFasta($genomeName);

my $cand_count = 0;
if (defined($ref_snp)) { $cand_count += scalar(keys %{$$ref_snp{$_}}) for keys %$ref_snp; }
if (defined($ref_del)) { $cand_count += scalar(keys %{$$ref_del{$_}}) for keys %$ref_del; }
if (defined($ref_ins)) { $cand_count += scalar(keys %{$$ref_ins{$_}}) for keys %$ref_ins; }
my $zero_var_skip = defined($ENV{ICORN2_ZERO_VAR_SKIP}) ? $ENV{ICORN2_ZERO_VAR_SKIP} : "yes";
if ($cand_count == 0 && lc($zero_var_skip) ne "no") {
  print "Zero passing variants (minQual=$minQual) in $vcfFile: skipping redundant SNP-o-matic FASTQ passes.\n";
  print "Reading solexa pair data from ${readRoot}_1.fastq.gz ... scanned 0 solexa reads, 0 (0.00%) matched , 0 total matches, 0 skipped.\n";
  print "Reading solexa pair data from ${readRoot}_1.fastq.gz ... scanned 0 solexa reads, 0 (0.00%) matched , 0 total matches, 0 skipped.\n";
  my (%empty_stats, %empty_cov, %empty_p1, %empty_p2);
  icornLib::writeString($ref_str, $resultName);
  icornLib::writeStatsV2(\%empty_stats, $resultName, \%empty_cov, $ref_str, \%empty_p1, \%empty_p2);
  exit 0;
}


  # Do the irstcorrection
  my ($ref_stats,$ref_shiftCoordinates);

  ($ref_str,$ref_stats)
	= icornLib::correctSequenceV2(0,$ref_str,
									 $ref_snp,
									 $ref_del,
									 $ref_ins);


  icornLib::writeString($ref_str,"$resultName.tmp");

  # Generate SNPoMatic pileups of both sequences (concurrently when >=2 threads available, preserving exact Ref->Qry stdout order)
  my $tot_threads = (defined($ENV{SNPOMATIC_TOTAL_THREADS}) && $ENV{SNPOMATIC_TOTAL_THREADS} =~ /^\d+$/ && $ENV{SNPOMATIC_TOTAL_THREADS} > 0)
                    ? int($ENV{SNPOMATIC_TOTAL_THREADS})
                    : ((defined($ENV{SNPOMATIC_THREADS}) && $ENV{SNPOMATIC_THREADS} =~ /^\d+$/ && $ENV{SNPOMATIC_THREADS} > 0)
                       ? int($ENV{SNPOMATIC_THREADS}) : 2);
  if ($tot_threads >= 2) {
    my $t_ref = int(($tot_threads + 1) / 2);
    my $t_qry = $tot_threads - $t_ref;
    $t_qry = 1 if $t_qry < 1;
    my $ref_out = "$pileupRef.stdout";
    my $qry_out = "$pileupQry.stdout";
    $| = 1;
    my $pid_ref = fork();
    die "fork failed for Ref SNPoMatic: $!\n" unless defined($pid_ref);
    if ($pid_ref == 0) {
      icornLib::callSubSNPoMaticPairedV2($genomeName, $pileupRef, $readRoot, $readRoot1FragmentSize, $t_ref, $ref_out);
      POSIX::_exit(0);
    }
    my $pid_qry = fork();
    if (!defined($pid_qry)) {
      waitpid($pid_ref, 0);
      die "fork failed for Qry SNPoMatic: $!\n";
    }
    if ($pid_qry == 0) {
      icornLib::callSubSNPoMaticPairedV2("$resultName.tmp", $pileupQry, $readRoot, $readRoot1FragmentSize, $t_qry, $qry_out);
      POSIX::_exit(0);
    }
    waitpid($pid_ref, 0);
    my $rc_ref = $?;
    waitpid($pid_qry, 0);
    my $rc_qry = $?;
    for my $sf ($ref_out, $qry_out) {
      if (-f $sf) {
        if (open(my $SFH, "<", $sf)) {
          print while <$SFH>;
          close($SFH);
        }
        unlink($sf);
      }
    }
    die "Concurrent SNPoMatic failed (ref_rc=$rc_ref, qry_rc=$rc_qry)\n" if ($rc_ref != 0 || $rc_qry != 0);
  } else {
    icornLib::callSubSNPoMaticPairedV2($genomeName, $pileupRef, $readRoot, $readRoot1FragmentSize, 1);
    icornLib::callSubSNPoMaticPairedV2("$resultName.tmp", $pileupQry, $readRoot, $readRoot1FragmentSize, 1);
  }

  #reload the reference string, as it was changed:
  my $ref_str2   = icornLib::getFasta($genomeName);

  my $ref_pileupRef = icornLib::getPileupSNPoMaticV2($pileupRef,$ref_coverage);

  my $ref_pileupQry = icornLib::getPileupSNPoMaticV2($pileupQry,$ref_coverage);
  unlink($pileupRef);
  unlink($pileupQry);
  unlink("$resultName.tmp");

  ## later the shift, as just for stats
 # my $ref_sizeChr   = icornLib::getSizeChr($ref_pileupRef);

  ($ref_str2,$ref_stats)    = icornLib::correctSequenceV2(2,$ref_str2,
												 $ref_snp,
												 $ref_del,
												 $ref_ins,
												 $ref_pileupRef,
												 $ref_pileupQry
												 );

  icornLib::writeString($ref_str2,$resultName);

  icornLib::writeStatsV2($ref_stats,$resultName,$ref_coverage,$ref_str2,
							$ref_pileupRef,$ref_pileupQry);

exit 0;
