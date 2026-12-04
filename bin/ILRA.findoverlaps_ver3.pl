#!/usr/bin/env perl
use strict;
use warnings;
use Data::Dumper;

my $blastfile         = shift;
my $bamfile           = shift;
my $fastafile         = shift;
my $out               = shift;
my $cov_threshold     = shift;
my $cov_threshold_dev = shift;
my $contained_dev     = shift;
my $overlap_dev       = shift;
my $notcov_ratio      = shift;
my $two_sided         = shift;

if (!defined($out)) {
    print "usage: ILRA.findoverlaps_ver3.pl <blastoutput> <bamfile> <fastafile> <output_name> <coverage_threshold> <coverage_threshold_deviation> [contained_end_dev=50] [overlap_end_dev=50] [notcovered_ratio=0.10] [two_sided=no]\n";
    exit 1;
}

$cov_threshold     = 0.50 unless defined($cov_threshold)     && $cov_threshold     ne "";
$cov_threshold_dev = 0.10 unless defined($cov_threshold_dev) && $cov_threshold_dev ne "";
$contained_dev     = 50   unless defined($contained_dev)     && $contained_dev     ne "";
$overlap_dev       = 50   unless defined($overlap_dev)       && $overlap_dev       ne "";
$notcov_ratio      = 0.10 unless defined($notcov_ratio)      && $notcov_ratio      ne "";
$two_sided         = "no" unless defined($two_sided)         && $two_sided         ne "";

my $newfastafile   = "mergedseq_"  . $out . ".fasta";
my $resultfile     = "results_"    . $out . ".txt";
my $logfile        = "log_"        . $out . ".txt";
my $containedfasta = "contained_"  . $out . ".fasta";
my $notcovered     = "notcovered_" . $out . ".fasta";
my $auditfile      = "overlap_audit_" . $out . ".tsv";
my $merges_tsv     = "overlap_merges_" . $out . ".tsv";

open(LOG, ">", $logfile) or die "problem writing logfile $logfile: $!";

# Pre-scan blastfile so per-base coverage is buffered ONLY inside candidate overlap intervals
my %needed_intervals;
my $raw_blast_rows = 0;
open(my $bfh, "<", $blastfile) or die "problem opening $blastfile: $!";
while (<$bfh>) {
    next if /^#/;
    chomp;
    my @v = split(/\t/);
    s/^\s+|\s+$// for @v;
    next unless @v >= 10;
    next if $v[0] eq $v[1];
    $raw_blast_rows++;
    my $len = $v[3];
    for my $pair ([$v[0], $v[6], $v[7]], [$v[1], $v[8], $v[9]]) {
        my ($id, $a, $b) = @$pair;
        my $minp = ($a < $b ? $a : $b) - $len;
        $minp = 1 if $minp < 1;
        my $maxp = ($a > $b ? $a : $b) + $len;
        push @{$needed_intervals{$id}}, [$minp, $maxp];
    }
}
close($bfh);

for my $id (sort keys %needed_intervals) {
    my @sorted = sort { $a->[0] <=> $b->[0] } @{$needed_intervals{$id}};
    my @merged = ($sorted[0]);
    for my $iv (@sorted[1..$#sorted]) {
        if ($iv->[0] <= $merged[-1][1] + 1) {
            $merged[-1][1] = $iv->[1] if $iv->[1] > $merged[-1][1];
        } else {
            push @merged, $iv;
        }
    }
    $needed_intervals{$id} = \@merged;
}

my ($ref_coverage, $ref_contig_sum, $ref_contig_cnt, $total_sum, $total_cnt) = loadCoverageStreaming($bamfile, \%needed_intervals);
my $genome_mean_cov = ($total_cnt > 0) ? ($total_sum / $total_cnt) : 0;

my $ref_notcovered = notCoveredFast($ref_contig_sum, $ref_contig_cnt, $notcov_ratio);
my ($ref_contained, $cnt_before_cov, $cnt_after_cov) = getcontained($blastfile, $ref_coverage, $ref_notcovered, $cov_threshold, $cov_threshold_dev, $total_sum, $total_cnt, $contained_dev, $two_sided);

my $size_notcov = scalar(@$ref_notcovered);
print "$size_notcov\n";

my @ignore = (@$ref_notcovered, @$ref_contained);
my $ref_blast = loadBlast($blastfile, \@ignore);
my $n_blast_after_filter = scalar(keys %$ref_blast);
print LOG "Blast results after filtering out contained and not covered sequences\nresults: $n_blast_after_filter\n\n";

my $ref_overlaps = findOverlaps($ref_blast, $overlap_dev);
my $n_end_overlaps = scalar(keys %$ref_overlaps);

$ref_overlaps = evaluateOverlapsFast($ref_overlaps, $ref_coverage, $cov_threshold, $cov_threshold_dev, $total_sum, $total_cnt, $two_sided);
my $n_cov_overlaps = scalar(keys %$ref_overlaps);
print LOG "Second filtering step: evaluate the coverage\nresults: $n_cov_overlaps\n\n";

$ref_overlaps = getmerging($ref_overlaps, $fastafile);
my $n_best_overlaps = scalar(keys %$ref_overlaps);

my ($ref_seq, $n_seq_in_merges) = readseq($fastafile, $ref_overlaps, $ref_contained, $ref_notcovered, $newfastafile, $containedfasta, $notcovered);
my ($ref_mergedseq, $n_merged_groups) = mergeoverlaps($ref_overlaps, $ref_seq, $resultfile, $merges_tsv);
writenewfasta($ref_mergedseq, $newfastafile);
close(LOG);

open(my $afh, ">", $auditfile) or die "problem writing $auditfile: $!";
print $afh "metric\tvalue\tdescription\n";
printf $afh "genome_mean_illumina_depth\t%.2f\tWhole-assembly mean short-read depth from Step 2b alignment\n", $genome_mean_cov;
print $afh "raw_megablast_candidate_hits\t$raw_blast_rows\tSelf-MegaBLAST inter-contig hits passing identity and length cutoffs\n";
print $afh "not_covered_contigs\t$size_notcov\tContigs with mean depth <= notcovered_ratio ($notcov_ratio) * genome mean\n";
print $afh "contained_before_coverage\t$cnt_before_cov\tContained contigs within contained_end_deviation ($contained_dev bp)\n";
print $afh "contained_after_coverage\t$cnt_after_cov\tContained contigs confirmed by low short-read coverage\n";
print $afh "blast_hits_after_filtering\t$n_blast_after_filter\tCandidate hits remaining after excluding contained/uncovered contigs\n";
print $afh "terminal_overlap_candidates\t$n_end_overlaps\tTerminal overlaps within overlap_end_deviation ($overlap_dev bp)\n";
print $afh "coverage_validated_overlaps\t$n_cov_overlaps\tOverlaps passing Illumina coverage threshold (Mc=$cov_threshold, Md=$cov_threshold_dev, two_sided=$two_sided)\n";
print $afh "non_conflicting_best_overlaps\t$n_best_overlaps\tBest non-conflicting overlaps selected for merging\n";
print $afh "input_contigs_merged\t$n_seq_in_merges\tInput contigs fused into merged sequences\n";
print $afh "merged_output_contigs\t$n_merged_groups\tNew fused contigs created (net contig reduction = $n_seq_in_merges - $n_merged_groups)\n";
close($afh);

exit 0;

sub loadCoverageStreaming {
    my ($bam, $needed) = @_;
    my $threads = $ENV{ILRA_THREADS} // 8;
    $threads = 8 unless $threads =~ /^\d+$/ && $threads >= 1;
    my $q_bam = quotemeta($bam);
    open(my $F, "-|", "samtools view -\@ $threads -u $q_bam | bedtools genomecov -bga -ibam stdin")
      or die "Problem streaming coverage from bam file $bam: $!\n";
    my (%cov, %csum, %ccnt);
    my $tot_sum = 0;
    my $tot_cnt = 0;
    my $cur_chr = "";
    my $ivs = undef;
    my $iv_idx = 0;
    while (<$F>) {
        chomp;
        my ($chr, $start0, $end0, $depth) = split(/\t/);
        my $run_len = $end0 - $start0;
        next if $run_len <= 0;
        if ($chr ne $cur_chr) {
            $cur_chr = $chr;
            $csum{$chr} //= 0;
            $ccnt{$chr} //= 0;
            $ivs = $needed->{$chr};
            $iv_idx = 0;
        }
        $csum{$chr} += $depth * $run_len;
        $ccnt{$chr} += $run_len;
        $tot_sum += $depth * $run_len;
        $tot_cnt += $run_len;
        if ($ivs && $depth != 0) {
            my $s1 = $start0 + 1;
            my $e1 = $end0;
            while ($iv_idx < @$ivs && $s1 > $ivs->[$iv_idx][1]) {
                $iv_idx++;
            }
            my $k = $iv_idx;
            while ($k < @$ivs && $ivs->[$k][0] <= $e1) {
                my $ov_s = ($s1 > $ivs->[$k][0]) ? $s1 : $ivs->[$k][0];
                my $ov_e = ($e1 < $ivs->[$k][1]) ? $e1 : $ivs->[$k][1];
                for (my $p = $ov_s; $p <= $ov_e; $p++) {
                    $cov{$chr}{$p} = $depth;
                }
                $k++;
            }
        }
    }
    close($F);
    return (\%cov, \%csum, \%ccnt, $tot_sum, $tot_cnt);
}

sub notCoveredFast {
    my ($csum, $ccnt, $ratio_thr) = @_;
    my $gsum = 0;
    my $gcnt = 0;
    for my $k (sort keys %$csum) {
        $gsum += $csum->{$k};
        $gcnt += $ccnt->{$k};
    }
    my $mean = ($gcnt > 0) ? ($gsum / $gcnt) : 0;
    my @nc;
    for my $k (sort keys %$csum) {
        my $len = $ccnt->{$k} || 1;
        my $avg = $csum->{$k} / $len;
        if ($avg <= $mean * $ratio_thr) {
            push @nc, $k;
        }
    }
    return \@nc;
}

sub getcontained {
    my ($blastfile, $coverage, $notcovered, $cov_threshold, $cov_threshold_dev, $tot_sum, $tot_cnt, $dev, $two_sided) = @_;
    my $align = loadBlast($blastfile, $notcovered);

    for my $key (sort { $a <=> $b } keys %$align) {
        if ($$align{$key}{queryID} eq $$align{$key}{subjectID}) {
            delete $$align{$key};
            next;
        }
        $$align{$key}{reversed} //= 0;

        if ($$align{$key}{s_start} <= $dev && $$align{$key}{s_end} >= $$align{$key}{s_length} - $dev) {
            $$align{$key}{contained} = "subject";
        }
        elsif ($$align{$key}{s_end} <= $dev && $$align{$key}{s_start} >= $$align{$key}{s_length} - $dev) {
            $$align{$key}{contained} = "subject";
            $$align{$key}{reversed} = 2;
        }
        elsif ($$align{$key}{q_start} <= $dev && $$align{$key}{q_end} >= $$align{$key}{q_length} - $dev) {
            $$align{$key}{contained} = "query";
        }
        elsif ($$align{$key}{q_end} <= $dev && $$align{$key}{q_start} >= $$align{$key}{q_length} - $dev) {
            $$align{$key}{contained} = "query";
            $$align{$key}{reversed} = 1;
        }
        else {
            delete $$align{$key};
        }
    }

    foreach my $key1 (sort { $a <=> $b } keys %$align) {
        foreach my $key2 (sort { $a <=> $b } keys %$align) {
            next if $key1 == $key2;
            next unless (exists $$align{$key1} && exists $$align{$key2});
            my $delete = 0;
            if ($$align{$key1}{subjectID} eq $$align{$key2}{queryID}
                && $$align{$key1}{queryID} eq $$align{$key2}{subjectID}) {
                if ($$align{$key1}{reversed} == 0 && $$align{$key2}{reversed} == 0) {
                    if ($$align{$key1}{s_start} == $$align{$key2}{q_start}
                        && $$align{$key1}{s_end} == $$align{$key2}{q_end}
                        && $$align{$key1}{q_start} == $$align{$key2}{s_start}
                        && $$align{$key1}{q_end} == $$align{$key2}{s_end}) {
                        $delete = 1;
                    }
                } else {
                    if ($$align{$key1}{s_start} == $$align{$key2}{q_end}
                        && $$align{$key1}{s_end} == $$align{$key2}{q_start}
                        && $$align{$key1}{q_start} == $$align{$key2}{s_end}
                        && $$align{$key1}{q_end} == $$align{$key2}{s_start}) {
                        $delete = 1;
                    }
                }
            }
            if ($delete == 1) {
                delete $$align{$key2};
            }
        }
    }

    my $n_before = scalar(keys %$align);
    print LOG "Contained before checking coverage: $n_before\n";

    evaluateOverlapsFast($align, $coverage, $cov_threshold, $cov_threshold_dev, $tot_sum, $tot_cnt, $two_sided);

    my $n_after = scalar(keys %$align);
    print LOG "Contained after checking coverage: $n_after\n";

    my @contained;
    foreach my $key (sort { $a <=> $b } keys %$align) {
        if ($$align{$key}{contained} eq "subject") {
            push(@contained, $$align{$key}{subjectID});
        }
        elsif ($$align{$key}{contained} eq "query") {
            push(@contained, $$align{$key}{queryID});
        }
    }
    return (\@contained, $n_before, $n_after);
}

sub loadBlast {
    my ($filename, $ignore) = @_;
    my %ignore = map { $_ => 1 } @$ignore;
    open(my $blast, "<", $filename) or die "problem opening blastfile $filename : $!\n";
    my %align;
    my $i = 1;
    LINE: while (<$blast>) {
        unless (/^#/) {
            chomp;
            my @values = split("\t");
            s/^\s+|\s+$// for @values;
            next LINE unless @values >= 14;
            if (exists($ignore{$values[0]}) || exists($ignore{$values[1]})) {
                next LINE;
            }
            $align{$i} = {
                queryID          => $values[0],
                subjectID        => $values[1],
                alignment_length => $values[3],
                q_start          => $values[6],
                q_end            => $values[7],
                s_start          => $values[8],
                s_end            => $values[9],
                q_length         => $values[12],
                s_length         => $values[13],
                reversed         => 0,
            };
            $i++;
        }
    }
    close($blast);
    return \%align;
}

sub findOverlaps {
    my ($align, $dev) = @_;

    foreach my $key (sort { $a <=> $b } keys %$align) {
        if ($$align{$key}{queryID} eq $$align{$key}{subjectID}) {
            delete $align->{$key};
            next;
        }
    }

    foreach my $key (sort { $a <=> $b } keys %$align) {
        my $delete = 1;
        if ($$align{$key}{q_end} >= ($$align{$key}{q_length} - $dev) && $$align{$key}{s_start} <= (1 + $dev)) {
            $delete = 0;
            $$align{$key}{q_align} = "right";
            $$align{$key}{s_align} = "left";
        } elsif ($$align{$key}{q_start} <= (1 + $dev) && $$align{$key}{s_end} >= ($$align{$key}{s_length} - $dev)) {
            $delete = 0;
            $$align{$key}{q_align} = "left";
            $$align{$key}{s_align} = "right";
        }

        if ($$align{$key}{q_start} >= $$align{$key}{q_end}) {
            if ($$align{$key}{q_start} >= ($$align{$key}{q_length} - $dev) && $$align{$key}{s_end} >= ($$align{$key}{s_length} - $dev)) {
                $delete = 0;
                $$align{$key}{reversed} = 1;
                $$align{$key}{q_align} = "right";
                $$align{$key}{s_align} = "right";
            } elsif ($$align{$key}{q_end} <= (1 + $dev) && $$align{$key}{s_start} <= (1 + $dev)) {
                $delete = 0;
                $$align{$key}{reversed} = 1;
                $$align{$key}{q_align} = "left";
                $$align{$key}{s_align} = "left";
            }
        }

        if ($$align{$key}{s_start} >= $$align{$key}{s_end}) {
            if ($$align{$key}{q_end} >= ($$align{$key}{q_length} - $dev) && $$align{$key}{s_start} >= ($$align{$key}{s_length} - $dev)) {
                $delete = 0;
                $$align{$key}{reversed} = 2;
                $$align{$key}{q_align} = "right";
                $$align{$key}{s_align} = "right";
            } elsif ($$align{$key}{q_start} <= (1 + $dev) && $$align{$key}{s_end} <= (1 + $dev)) {
                $delete = 0;
                $$align{$key}{reversed} = 2;
                $$align{$key}{q_align} = "left";
                $$align{$key}{s_align} = "left";
            }
        }

        if ($delete == 1) {
            delete $align->{$key};
        }
    }

    foreach my $key1 (sort { $a <=> $b } keys %$align) {
        foreach my $key2 (sort { $a <=> $b } keys %$align) {
            next if $key1 == $key2;
            next unless (exists $$align{$key1} && exists $$align{$key2});
            my $delete = 0;
            if ($$align{$key1}{subjectID} eq $$align{$key2}{queryID}
                && $$align{$key1}{queryID} eq $$align{$key2}{subjectID}) {
                if ($$align{$key1}{reversed} == 0 && $$align{$key2}{reversed} == 0) {
                    if ($$align{$key1}{s_start} == $$align{$key2}{q_start}
                        && $$align{$key1}{s_end} == $$align{$key2}{q_end}
                        && $$align{$key1}{q_start} == $$align{$key2}{s_start}
                        && $$align{$key1}{q_end} == $$align{$key2}{s_end}) {
                        $delete = 1;
                    }
                } else {
                    if ($$align{$key1}{s_start} == $$align{$key2}{q_end}
                        && $$align{$key1}{s_end} == $$align{$key2}{q_start}
                        && $$align{$key1}{q_start} == $$align{$key2}{s_end}
                        && $$align{$key1}{q_end} == $$align{$key2}{s_start}) {
                        $delete = 1;
                    }
                }
            }
            if ($delete == 1) {
                delete $align->{$key2};
            }
        }
    }

    my $number = scalar(keys %$align);
    print LOG "First filtering step: search for overlap alignments\nresults: $number\n\n";
    return $align;
}

sub evaluateOverlapsFast {
    my ($overlaps, $coverage, $target_ratio, $allowed_deviation, $tot_sum, $tot_cnt, $two_sided) = @_;
    my $mean = ($tot_cnt > 0) ? ($tot_sum / $tot_cnt) : 1;
    $mean = 1 if $mean <= 0;

    foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        my $length = $$overlaps{$key}{alignment_length};
        my $s_id = $$overlaps{$key}{subjectID};
        my $q_id = $$overlaps{$key}{queryID};
        my ($s_start, $q_start);
        my $rev = $$overlaps{$key}{reversed} // 0;
        if ($rev == 0) {
            $s_start = $$overlaps{$key}{s_start};
            $q_start = $$overlaps{$key}{q_start};
        } elsif ($rev == 1) {
            $s_start = $$overlaps{$key}{s_start};
            $q_start = $$overlaps{$key}{q_end};
        } elsif ($rev == 2) {
            $s_start = $$overlaps{$key}{s_end};
            $q_start = $$overlaps{$key}{q_start};
        }
        my $sum_overlap = 0;
        for my $index (0..($length - 1)) {
            my $cov1 = $$coverage{$s_id}{$s_start + $index} // 0;
            my $cov2 = $$coverage{$q_id}{$q_start + $index} // 0;
            $sum_overlap += $cov1 + $cov2;
        }
        my $mean_overlap = $sum_overlap / ($length * 2);
        my $frac = $mean_overlap / $mean;
        my $x = $allowed_deviation;
        if (lc($two_sided) eq "yes") {
            unless ($frac >= ($target_ratio - $x) && $frac <= ($target_ratio + $x)) {
                delete($$overlaps{$key});
            }
        } else {
            unless ($frac <= ($target_ratio + $x)) {
                delete($$overlaps{$key});
            }
        }
    }
    return $overlaps;
}

sub getmerging {
    my ($overlaps, $fasta) = @_;
    my %seqnames;
    foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        $seqnames{$$overlaps{$key}{queryID}}   = 1;
        $seqnames{$$overlaps{$key}{subjectID}} = 1;
    }

    my @merging;
    my @nomerging;

    for my $name (sort keys %seqnames) {
        my %data;
        my @align;
        my @order;

        for my $key (sort { $a <=> $b } keys %$overlaps) {
            if ($$overlaps{$key}{queryID} eq $name) {
                push(@align, $key);
                push(@order, $$overlaps{$key}{q_align});
                my $length = $$overlaps{$key}{s_length} + $$overlaps{$key}{q_length} - 2 * $$overlaps{$key}{alignment_length};
                $data{$key} = { length => $length, position => $$overlaps{$key}{q_align} };
            } elsif ($$overlaps{$key}{subjectID} eq $name) {
                push(@align, $key);
                push(@order, $$overlaps{$key}{s_align});
                my $length = $$overlaps{$key}{s_length} + $$overlaps{$key}{q_length} - 2 * $$overlaps{$key}{alignment_length};
                $data{$key} = { length => $length, position => $$overlaps{$key}{s_align} };
            }
        }

        my %counts = (left => 0, right => 0);
        $counts{$_}++ for @order;

        if ($counts{left} <= 1 && $counts{right} <= 1) {
            push(@merging, @align);
            next;
        } elsif ($counts{left} > 1 && $counts{right} <= 1) {
            my ($max, $maxkey) = (0, undef);
            for my $i (sort { $a <=> $b } keys %data) {
                if ($data{$i}{position} eq "left" && $data{$i}{length} > $max) {
                    $max = $data{$i}{length};
                    $maxkey = $i;
                }
            }
            push(@merging, $maxkey) if defined $maxkey;
            for my $i (sort { $a <=> $b } keys %data) {
                push(@nomerging, $i) if ($data{$i}{position} eq "left" && (!defined($maxkey) || $i != $maxkey));
                push(@merging,   $i) if ($data{$i}{position} eq "right");
            }
        } elsif ($counts{right} > 1 && $counts{left} <= 1) {
            my ($max, $maxkey) = (0, undef);
            for my $i (sort { $a <=> $b } keys %data) {
                if ($data{$i}{position} eq "right" && $data{$i}{length} > $max) {
                    $max = $data{$i}{length};
                    $maxkey = $i;
                }
            }
            push(@merging, $maxkey) if defined $maxkey;
            for my $i (sort { $a <=> $b } keys %data) {
                push(@nomerging, $i) if ($data{$i}{position} eq "right" && (!defined($maxkey) || $i != $maxkey));
                push(@merging,   $i) if ($data{$i}{position} eq "left");
            }
        } else {
            my ($maxL, $maxkeyL) = (0, undef);
            for my $i (sort { $a <=> $b } keys %data) {
                if ($data{$i}{position} eq "left" && $data{$i}{length} > $maxL) {
                    $maxL = $data{$i}{length};
                    $maxkeyL = $i;
                }
            }
            push(@merging, $maxkeyL) if defined $maxkeyL;
            for my $i (sort { $a <=> $b } keys %data) {
                push(@nomerging, $i) if ($data{$i}{position} eq "left" && (!defined($maxkeyL) || $i != $maxkeyL));
            }

            my ($maxR, $maxkeyR) = (0, undef);
            for my $i (sort { $a <=> $b } keys %data) {
                if ($data{$i}{position} eq "right" && $data{$i}{length} > $maxR) {
                    $maxR = $data{$i}{length};
                    $maxkeyR = $i;
                }
            }
            push(@merging, $maxkeyR) if defined $maxkeyR;
            for my $i (sort { $a <=> $b } keys %data) {
                push(@nomerging, $i) if ($data{$i}{position} eq "right" && (!defined($maxkeyR) || $i != $maxkeyR));
            }
        }
    }

    my %seen_no = map { $_ => 1 } @nomerging;
    my %results;
    for my $item (@merging) {
        $results{$item} = 1 unless exists $seen_no{$item};
    }

    foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        delete $overlaps->{$key} unless exists($results{$key});
    }

    my $number = scalar(keys %$overlaps);
    print LOG "Third filtering step: get best alignments when there are more than one for one sequence \nalignments: $number\n";
    return $overlaps;
}

sub readseq {
    my ($fastafile, $overlaps, $contained, $notcovered, $newname, $containedname, $notcoveredname) = @_;
    my %sequences;
    foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        $sequences{$$overlaps{$key}{queryID}}   = 1;
        $sequences{$$overlaps{$key}{subjectID}} = 1;
    }
    my %contained  = map { $_ => 1 } @$contained;
    my %notcovered = map { $_ => 1 } @$notcovered;

    open(my $fasta,          "<", $fastafile)      or die "problem opening fasta file $fastafile: $!\n";
    open(my $newfasta,       ">", $newname)        or die "problem writing to new fasta file $newname: $!\n";
    open(my $containedfasta, ">", $containedname)  or die "problem writing to new fasta file $containedname: $!\n";
    open(my $notcoveredfasta,">", $notcoveredname) or die "problem writing to new fasta file $notcoveredname: $!\n";

    my %seqs;
    my $header = "";
    my $test = 0;

    while (<$fasta>) {
        chomp();
        if (/^>(.+)/) {
            my $name = $1;
            if (exists($sequences{$name})) {
                $test = 1;
                $header = $name;
                next;
            } elsif (exists($contained{$name})) {
                $test = 2;
            } elsif (exists($notcovered{$name})) {
                $test = 3;
            } else {
                $test = 4;
            }
        }
        if ($test == 1) {
            $seqs{$header} .= $_;
        } elsif ($test == 2) {
            print $containedfasta "$_\n";
        } elsif ($test == 3) {
            print $notcoveredfasta "$_\n";
        } else {
            print $newfasta "$_\n";
        }
    }
    close($fasta);
    close($newfasta);
    close($containedfasta);
    close($notcoveredfasta);

    my $number = scalar(keys %seqs);
    print LOG "sequences: $number\n";
    return (\%seqs, $number);
}

sub mergeoverlaps {
    my ($overlaps, $seq, $resultname, $merges_tsv_file) = @_;
    my %mergedseq;

    open(my $results, ">", $resultname)      or die "problem writing result file $resultname: $!\n";
    open(my $mtsv,    ">", $merges_tsv_file) or die "problem writing merges tsv $merges_tsv_file: $!\n";
    print $mtsv "merged_contig\tfirst_contig\tfirst_start\tfirst_end\tsecond_contig\tsecond_start\tsecond_end\n";

    my $ref_groups = getgroups($overlaps);
    print Dumper $ref_groups;

    my $number_groups = scalar(keys %$ref_groups);
    print LOG "merged sequences: $number_groups\n\n";

    my $hash = changestructure($overlaps);

    foreach my $merge (sort { $a <=> $b } keys %$ref_groups) {
        my @names = sort keys %{$$ref_groups{$merge}};
        my $startseq = "";

        my $newname = "newseq" . $merge;
        print $results "$newname\n";

        STARTSEQ: foreach my $name (@names) {
            my %helper;
            foreach my $key (sort { $a <=> $b } keys %$hash) {
                if (exists($$hash{$key}{$name})) {
                    $helper{$name}{$key} = 1;
                }
            }
            if (scalar(keys %{$helper{$name}}) == 1) {
                $startseq = $name;
                my ($key) = sort { $a <=> $b } keys %{$helper{$name}};
                if ($$hash{$key}{$name}{align} eq "right") {
                    last STARTSEQ;
                }
            }
        }

        if ($startseq eq "") {
            print $results "problem: no start sequence\n";
            next;
        }

        my $firstseq = $startseq;
        my $secondseq;
        my $alignment;
        delete $$ref_groups{$merge}{$firstseq};
        my $mergedseq = "";

        while (scalar(keys %{$$ref_groups{$merge}}) > 0) {
            foreach my $key (sort { $a <=> $b } keys %$hash) {
                if (exists($$hash{$key}{$firstseq})) {
                    $alignment = $key;
                    my @both = sort keys %{$$hash{$key}};
                    @both = grep { $_ ne $firstseq } @both;
                    $secondseq = $both[0];
                    last;
                }
            }

            print "$firstseq \t$$hash{$alignment}{$firstseq}{start} \t$$hash{$alignment}{$firstseq}{end}";
            print $results "$firstseq \t$$hash{$alignment}{$firstseq}{start} \t$$hash{$alignment}{$firstseq}{end} \t";
            print $results "$secondseq \t$$hash{$alignment}{$secondseq}{start} \t$$hash{$alignment}{$secondseq}{end} \n";
            print $mtsv "$newname\t$firstseq\t$$hash{$alignment}{$firstseq}{start}\t$$hash{$alignment}{$firstseq}{end}\t$secondseq\t$$hash{$alignment}{$secondseq}{start}\t$$hash{$alignment}{$secondseq}{end}\n";

            my $addseq = "";
            my $reversed = $$overlaps{$alignment}{reversed} // 0;

            if ($firstseq eq $startseq) {
                if ($$hash{$alignment}{$firstseq}{align} eq "right" && $reversed == 0) {
                    $mergedseq = substr($$seq{$firstseq}, 0, $$hash{$alignment}{$firstseq}{end});
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "right" && $reversed != 0) {
                    my $end = (($$hash{$alignment}{$firstseq}{reversed} // 0) == 0)
                              ? $$hash{$alignment}{$firstseq}{end}
                              : $$hash{$alignment}{$firstseq}{start};
                    $mergedseq = substr($$seq{$firstseq}, 0, $end);
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "left" && $reversed == 0) {
                    my $s = substr($$seq{$firstseq}, $$hash{$alignment}{$firstseq}{start});
                    $mergedseq = rev_comp($s);
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "left" && $reversed != 0) {
                    my $end = (($$hash{$alignment}{$firstseq}{reversed} // 0) == 0)
                              ? $$hash{$alignment}{$firstseq}{start}
                              : $$hash{$alignment}{$firstseq}{end};
                    my $s = substr($$seq{$firstseq}, $end);
                    $mergedseq = rev_comp($s);
                }
            } else {
                my $trim_n = 0;
                my $frev = $$hash{$alignment}{$firstseq}{reversed} // 0;
                if ($$hash{$alignment}{$firstseq}{align} eq "right" && $frev == 0) {
                    $trim_n = $$hash{$alignment}{$firstseq}{length} - $$hash{$alignment}{$firstseq}{end};
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "right" && $frev != 0) {
                    $trim_n = $$hash{$alignment}{$firstseq}{length} - $$hash{$alignment}{$firstseq}{start};
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "left" && $frev == 0) {
                    $trim_n = $$hash{$alignment}{$firstseq}{start};
                } elsif ($$hash{$alignment}{$firstseq}{align} eq "left" && $frev != 0) {
                    $trim_n = $$hash{$alignment}{$firstseq}{end};
                }
                my $length = length($mergedseq);
                $mergedseq = substr($mergedseq, 0, $length - $trim_n);
            }

            my $srev = $$hash{$alignment}{$secondseq}{reversed} // 0;
            if ($$hash{$alignment}{$secondseq}{align} eq "left" && $reversed == 0) {
                $addseq = substr($$seq{$secondseq}, $$hash{$alignment}{$secondseq}{end});
            } elsif ($$hash{$alignment}{$secondseq}{align} eq "left" && $reversed != 0) {
                my $pos = ($srev == 0) ? $$hash{$alignment}{$secondseq}{end} : $$hash{$alignment}{$secondseq}{start};
                $addseq = substr($$seq{$secondseq}, $pos);
            } elsif ($$hash{$alignment}{$secondseq}{align} eq "right" && $reversed == 0) {
                my $s = substr($$seq{$secondseq}, 0, $$hash{$alignment}{$secondseq}{start});
                $addseq = rev_comp($s);
            } elsif ($$hash{$alignment}{$secondseq}{align} eq "right" && $reversed != 0) {
                my $pos = ($srev == 0) ? $$hash{$alignment}{$secondseq}{start} : $$hash{$alignment}{$secondseq}{end};
                my $s = substr($$seq{$secondseq}, 0, $pos);
                $addseq = rev_comp($s);
            }

            $mergedseq .= $addseq;
            delete $$hash{$alignment};
            delete $$ref_groups{$merge}{$secondseq};
            $firstseq = $secondseq;
        }
        $mergedseq{$newname} = $mergedseq;
    }

    close($results);
    close($mtsv);
    return (\%mergedseq, $number_groups);
}

sub changestructure {
    my $overlaps = shift;
    my %hash;
    foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        $hash{$key} = {
            $$overlaps{$key}{queryID} => {
                start    => $$overlaps{$key}{q_start},
                end      => $$overlaps{$key}{q_end},
                align    => $$overlaps{$key}{q_align},
                a_length => $$overlaps{$key}{alignment_length},
                length   => $$overlaps{$key}{q_length},
                reversed => 0,
            },
            $$overlaps{$key}{subjectID} => {
                start    => $$overlaps{$key}{s_start},
                end      => $$overlaps{$key}{s_end},
                align    => $$overlaps{$key}{s_align},
                a_length => $$overlaps{$key}{alignment_length},
                length   => $$overlaps{$key}{s_length},
                reversed => 0,
            }
        };
        if (($$overlaps{$key}{reversed} // 0) == 1) {
            $hash{$key}{$$overlaps{$key}{queryID}}{reversed} = 1;
        } elsif (($$overlaps{$key}{reversed} // 0) == 2) {
            $hash{$key}{$$overlaps{$key}{subjectID}}{reversed} = 1;
        }
    }
    return \%hash;
}

sub getgroups {
    my $overlaps = shift;
    my $countalign = 0;
    my %groups;

    LOOP: foreach my $key (sort { $a <=> $b } keys %$overlaps) {
        my $name1 = $$overlaps{$key}{queryID};
        my $name2 = $$overlaps{$key}{subjectID};

        foreach my $keyalign (sort { $a <=> $b } keys %groups) {
            if (exists($groups{$keyalign}{$name1}) || exists($groups{$keyalign}{$name2})) {
                next LOOP;
            }
        }
        $countalign++;
        $groups{$countalign} = { $name1 => 1, $name2 => 1 };

        my $check = 1;
        while ($check != 0) {
            my $oldsize = scalar(keys %{$groups{$countalign}});
            foreach my $key2 (sort { $a <=> $b } keys %$overlaps) {
                my $name3 = $$overlaps{$key2}{queryID};
                my $name4 = $$overlaps{$key2}{subjectID};
                if (exists($groups{$countalign}{$name3}) || exists($groups{$countalign}{$name4})) {
                    $groups{$countalign}{$name3} = 1;
                    $groups{$countalign}{$name4} = 1;
                }
            }
            my $newsize = scalar(keys %{$groups{$countalign}});
            $check = $oldsize - $newsize;
        }
    }
    return \%groups;
}

sub rev_comp {
    my $dna = shift;
    my $revcomp = reverse($dna);
    $revcomp =~ tr/ACGTacgt/TGCAtgca/;
    return $revcomp;
}

sub writenewfasta {
    my ($newseq, $newname) = @_;
    open(my $newfasta, ">>", $newname) or die "problem to write to new fasta file $newname: $!\n";
    foreach my $key (sort keys %$newseq) {
        print $newfasta ">$key\n";
        my $sequence = $$newseq{$key};
        my $length = 70;
        while (my $chunk = substr($sequence, 0, $length, "")) {
            print $newfasta "$chunk\n";
        }
    }
    close($newfasta);
}
