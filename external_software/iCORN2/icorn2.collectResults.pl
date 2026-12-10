#!/usr/bin/env perl

use strict;
use warnings;


if ($#ARGV != 0) {
    print STDERR "Usage: $0 ICORN_output_directory

Gathers stats for each iteration of ICORN.
Output is to terminal in tab-separated format
";
    exit(1);
}

my $root_dir = $ARGV[0];

# Use the listing of icorn2 correct*.o files to get maximum iteration reached
my @files = glob("$root_dir/out.ICORN2.CORRECT.*.o");
my $total_iterations = 0;
for my $f (@files) {
    if ($f =~ /\.(\d+)\.o$/ && $1 > $total_iterations) {
        $total_iterations = $1;
    }
}
if ($total_iterations == 0) {
    print STDERR "Error getting iteration number from '$root_dir/out.ICORN2.CORRECT.*.o'\n";
    exit(1);
}


print "#iter\tperfect1\tperfect1%\tperfect2\tperfect2%\tSNP\tINS\tDEL\tHETERO\tRej.SNP\tRej.INS\tRej.DEL\n";

# gather stats on each iteration
for my $i (1..$total_iterations) {

    # get perfect mapped reads stats (prefer a chunk that ran SNP-o-matic rather than a 0-variant fast-path chunk)
    my @iter_o = sort glob("$root_dir/out.ICORN2.CORRECT.*.$i.o");
    my $perfect_1 = 0;
    my $perfect_1_pc = "0.00";
    my $perfect_2 = 0;
    my $perfect_2_pc = "0.00";
    for my $fname (@iter_o) {
        open F, $fname or next;
        my ($p1, $p1c, $p2, $p2c) = (-1, "0.00", 0, "0.00");
        my $scanned_n = 0;
        while (<F>) {
            if (/^Reading solexa pair data from .*scanned (\d+) solexa reads, (\d+) \((\d+\.\d+)\%\)/) {
                if ($p1 == -1) {
                    $scanned_n = $1;
                    $p1 = $2;
                    $p1c = $3;
                }
                else {
                    $p2 = $2;
                    $p2c = $3;
                }
            }
        }
        close F;
        if ($p1 != -1) {
            $perfect_1 = $p1; $perfect_1_pc = $p1c;
            $perfect_2 = $p2; $perfect_2_pc = $p2c;
            last if $scanned_n > 0;
        }
    }

    # get SNP/indel stats
    my @files = glob("$root_dir/ICORN2_$i/*.General.stats");
    if ($#files != 0) {
        print STDERR "Too many files! $root_dir/ICORN2_$i/*.General.stats\n";
        exit(1);
    }
    my $fname = $files[0];
    my $type;
    my %counts;
    open F, $fname or die "Error opening '$fname'\n";
    while (my $line = <F>) {
        chomp $line;
        if ($line !~/\t/){
            $type = $line;
            $counts{$type} = 0;
        }
        else {
            my (undef, $n) = split(/\t/, $line);
            $counts{$type} += $n;
        }
    }

    close F;

    # print the results for this iteration
    print join("\t", $i,
        $perfect_1, $perfect_1_pc, $perfect_2, $perfect_2_pc,
        $counts{SNP}, $counts{INS}, $counts{DEL}, $counts{HETERO},
        $counts{'Rej.SNP'}, $counts{'Rej.INS'}, $counts{'Rej.DEL'}) . "\n";
}

