#!/usr/bin/env perl
# Measures how much xrate's results change when an alignment is cut into
# windows, as the JBrowse plugin does for long alignments
# (jbrowse/packages/plugin-xrate/src/core/windows.ts). See doc/Windowing.md.
#
# Usage: window-error.pl [options] GRAMMAR ALIGNMENT
#
# Two modes:
#
#   --mode edge (default)  Cuts the alignment at several points and runs the
#                          prefix and the suffix of each cut. Reports, for
#                          each distance d from the cut, how much the results
#                          d columns inside the piece differ from the
#                          whole-alignment results. This isolates one window
#                          boundary and gives the decay of the boundary
#                          effect with distance.
#
#   --mode windows         Cuts the alignment into overlapping windows of
#                          --size columns with --overlap columns of overlap,
#                          merges the windows' results the way the plugin
#                          does (each column from the window whose core
#                          contains it; each base pair from the window whose
#                          core contains its midpoint), and reports how much
#                          the merged result differs from the whole-alignment
#                          result.
#
# Options:
#   --xrate CMD      how to run xrate (default: bin/xrate)
#   --out DIR        directory for the runs' files (default: a temporary one)
#   --args 'ARGS'    extra arguments for every run, e.g. '-l 100 -pp -mpp 0.01'
#   --cuts LIST      comma-separated cut points for --mode edge
#                    (default: every tenth of the alignment)
#   --maxdist N      largest distance reported by --mode edge (default 2000)
#   --size N         window size for --mode windows
#   --overlap N      overlap for --mode windows (repeatable: one run each)
#   --pairs STATES   comma-separated names of the grammar's base-pair states
#                    (GFF types), or a Perl regex in //; their posterior
#                    probabilities are compared as well
#   --row NAME       compare only these #=GC rows (repeatable; default: all)
#   --minpair P      ignore base pairs whose probability is at most P in both
#                    runs: xrate only reports pairs above -mpp, so pairs at
#                    that threshold otherwise show up as differences of -mpp
#   --rescale        divide each piece's posteriors by the median of their
#                    ratio to the whole-alignment run first, which removes
#                    the constant factor between runs that comes from
#                    xrate's integer log-probability arithmetic
#   --quiet          don't print the xrate command lines
#
# Runs in the top-level directory of the repository. Base-pair probabilities
# need -pp in --args; wiggle tracks are collected automatically if the
# grammar has any.

use strict;
use warnings;
use FindBin;
use Cwd qw(abs_path);
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use Getopt::Long;
use List::Util qw(max min sum);
use Time::HiRes qw(time);

my $root = abs_path ("$FindBin::Bin/../..");
chdir $root or die "Can't cd to $root: $!\n";

my ($xrate, $out, $extra, $cuts, $maxdist, $size, $pairs, $quiet, $rescale, $minpair) =
    ('bin/xrate', undef, '', undef, 2000, undef, undef, 0, 0, 0);
my (@overlaps, @rows);
my $mode = 'edge';
GetOptions ('xrate=s' => \$xrate, 'out=s' => \$out, 'args=s' => \$extra, 'mode=s' => \$mode,
	    'cuts=s' => \$cuts, 'maxdist=i' => \$maxdist, 'size=i' => \$size,
	    'overlap=i' => \@overlaps, 'pairs=s' => \$pairs, 'row=s' => \@rows, 'quiet' => \$quiet,
	    'rescale' => \$rescale, 'minpair=f' => \$minpair)
    or usage();
my ($grammar, $alignment) = @ARGV;
usage() unless defined $grammar && defined $alignment;
die "--mode must be edge or windows\n" unless $mode =~ /^(edge|windows)$/;
die "--mode windows needs --size\n" if $mode eq 'windows' && !defined $size;
sub usage { die "Usage: $0 [options] GRAMMAR ALIGNMENT  (see the comments in $0)\n" }

my $pair_match = !defined $pairs ? undef
    : $pairs =~ m{^/(.*)/$} ? do { my $re = qr/$1/; sub { $_[0] =~ $re } }
    : do { my %s = map { ($_ => 1) } split /,/, $pairs; sub { $s{$_[0]} } };
my %want_row = map { ($_ => 1) } @rows;

$out //= tempdir ('window-error-XXXXXX', TMPDIR => 1);
make_path ($out);

my $aln = read_stockholm ($alignment);
my $N = $aln->{columns};
print "# $grammar on $alignment: $N columns, ", scalar @{$aln->{names}}, " rows; files in $out\n";
print "# xrate args: $extra\n" if $extra ne '';

# The reference: the whole alignment, run in one piece.
my $whole;
$whole = run_piece ('whole', 0, $N);

$mode eq 'edge' ? edge_mode() : windows_mode();
exit 0;

# ---------------------------------------------------------------------------
# Mode "edge": one window boundary at a time

sub edge_mode {
    my @cut = defined $cuts ? split (/,/, $cuts)
	: map { int ($N * $_ / 10) } 1..9;
    @cut = grep { $_ > 0 && $_ < $N } @cut;
    die "No usable cut points\n" unless @cut;
    print "# cuts at @cut\n";

    # error[series][distance] = list of absolute differences
    my (%error, %disagree, %total);
    for my $cut (@cut) {
	# the suffix [cut, N): its left edge is the boundary
	my $suffix = run_piece ("suffix$cut", $cut, $N - $cut);
	collect ($whole, $suffix, $cut, +1, \%error, \%disagree, \%total);
	# the prefix [0, cut): its right edge is the boundary
	my $prefix = run_piece ("prefix$cut", 0, $cut);
	collect ($whole, $prefix, 0, -1, \%error, \%disagree, \%total, $cut);
    }
    report (\%error, \%disagree, \%total);
}

# Compares one piece with the whole-alignment run, bucketing by distance from
# the boundary. $offset is the piece's first column; $dir is +1 if the
# boundary is the piece's left edge (distance = column - offset) and -1 if it
# is the right edge (distance = $edge - 1 - column).
sub collect {
    my ($ref, $piece, $offset, $dir, $error, $disagree, $total, $edge) = @_;
    my $distance = $dir > 0 ? sub { $_[0] - $offset } : sub { $edge - 1 - $_[0] };

    for my $track (sort keys %{$piece->{values}}) {
	next unless $ref->{values}{$track};
	my $a = $ref->{values}{$track};
	my $b = $piece->{values}{$track};
	for (my $k = 0; $k < @$b; $k++) {
	    my $c = $offset + $k;
	    my $d = $distance->($c);
	    next if $d < 0 || $d > $maxdist;
	    push @{$error->{"wiggle $track"}{$d}}, abs ($a->[$c] - $b->[$k]);
	}
    }
    for my $row (sort keys %{$piece->{rows}}) {
	next unless $ref->{rows}{$row};
	next if %want_row && !$want_row{$row};
	my @a = split //, $ref->{rows}{$row};
	my @b = split //, $piece->{rows}{$row};
	for (my $k = 0; $k < @b; $k++) {
	    my $c = $offset + $k;
	    my $d = $distance->($c);
	    next if $d < 0 || $d > $maxdist;
	    $total->{"row $row"}{$d}++;
	    $disagree->{"row $row"}{$d}++ if $a[$c] ne $b[$k];
	}
    }
    if ($pair_match) {
	# a pair is compared at the distance of the column of it nearest the
	# boundary: that is how far the window has to reach to see it right
	my %seen;
	for my $key (keys %{$piece->{pairs}}, keys %{$ref->{pairs}}) {
	    next if $seen{$key}++;
	    my ($i, $j) = split /:/, $key;
	    my $d = min ($distance->($i), $distance->($j));
	    next if $d < 0 || $d > $maxdist;
	    # only pairs the piece could have found at all
	    next if $i < $piece->{start} || $j >= $piece->{start} + $piece->{len};
	    my $p = $ref->{pairs}{$key} // 0;
	    my $q = $piece->{pairs}{$key} // 0;
	    next if max ($p, $q) <= $minpair;
	    push @{$error->{'base pairs'}{$d}}, abs ($p - $q);
	}
    }
}

# ---------------------------------------------------------------------------
# Mode "windows": the plugin's scheme, end to end

sub windows_mode {
    for my $overlap (@overlaps ? @overlaps : (0)) {
	my @window = plan_windows ($N, $size, $overlap);
	printf "\n=== window %d, overlap %d: %d windows\n", $size, $overlap, scalar @window;
	my (%values, %rows, %pairs);
	my $k = 0;
	for my $w (@window) {
	    my $piece = run_piece ("w$size-$overlap-$k", $w->{start}, $w->{end} - $w->{start});
	    for my $track (keys %{$piece->{values}}) {
		for (my $c = $w->{core_start}; $c < $w->{core_end}; $c++) {
		    $values{$track}[$c] = $piece->{values}{$track}[$c - $w->{start}];
		}
	    }
	    for my $row (keys %{$piece->{rows}}) {
		my @ch = split //, $piece->{rows}{$row};
		for (my $c = $w->{core_start}; $c < $w->{core_end}; $c++) {
		    $rows{$row}[$c] = $ch[$c - $w->{start}];
		}
	    }
	    if ($pair_match) {
		for my $key (keys %{$piece->{pairs}}) {
		    my ($i, $j) = split /:/, $key;
		    my $mid = int (($i + $j) / 2);
		    next unless $mid >= $w->{core_start} && $mid < $w->{core_end}
			&& $i >= $w->{start} && $j < $w->{end};
		    $pairs{$key} = $piece->{pairs}{$key};
		}
	    }
	    ++$k;
	}
	# compare with the whole-alignment run
	for my $track (sort keys %values) {
	    next unless $whole->{values}{$track};
	    my @e = map { abs (($values{$track}[$_] // 0) - $whole->{values}{$track}[$_]) } 0..$N-1;
	    printf "wiggle %-14s max %.4f  rms %.5f  mean %.5f  columns over 0.01: %d\n",
		$track, max (@e), rms (@e), sum (@e) / @e, scalar grep { $_ > .01 } @e;
	}
	for my $row (sort keys %rows) {
	    next unless $whole->{rows}{$row};
	    next if %want_row && !$want_row{$row};
	    my @a = split //, $whole->{rows}{$row};
	    my $bad = grep { ($rows{$row}[$_] // '?') ne $a[$_] } 0..$N-1;
	    printf "row    %-14s %d of %d columns differ (%.3f%%)\n", $row, $bad, $N, 100 * $bad / $N;
	}
	if ($pair_match) {
	    my %key = map { ($_ => 1) } (keys %pairs, keys %{$whole->{pairs}});
	    my @e = map { abs (($pairs{$_} // 0) - ($whole->{pairs}{$_} // 0)) } keys %key;
	    printf "pairs  %-14s %d pairs in either run; max %.4f  rms %.5f  over 0.01: %d\n",
		'', scalar @e, (@e ? max (@e) : 0), rms (@e), scalar grep { $_ > .01 } @e;
	}
    }
}

# planWindows() of windows.ts, in Perl: cores tile [0, N), each boundary in
# the middle of an overlap.
sub plan_windows {
    my ($length, $size, $overlap) = @_;
    die "Window size must be positive\n" unless $size > 0;
    die "Overlap must be at least 0 and less than the window size\n" unless $overlap >= 0 && $overlap < $size;
    return ({ start => 0, end => $length, core_start => 0, core_end => $length }) if $length <= $size;
    my $step = $size - $overlap;
    my @start;
    for (my $s = 0; $s + $size < $length; $s += $step) { push @start, $s }
    push @start, $length - $size;
    my @w = map { { start => $_, end => $_ + $size } } @start;
    for my $k (0..$#w) {
	$w[$k]{core_start} = $k == 0 ? 0 : $w[$k-1]{core_end};
	$w[$k]{core_end} = $k < $#w ? int (($w[$k+1]{start} + $w[$k]{end}) / 2) : $length;
    }
    return @w;
}

# ---------------------------------------------------------------------------
# Reporting

sub report {
    my ($error, $disagree, $total) = @_;
    my @d = sort { $a <=> $b } distances ($error, $total);
    # bucket the distances geometrically, so that the table is short
    my @edge = (0, 1, 2, 3, 5, 8, 12, 20, 30, 50, 75, 100, 150, 200, 300, 400, 600, 800, 1200, 1600, 2400, 3200, 5000);
    for my $series (sort keys %$error) {
	print "\n$series: largest and root-mean-square difference from the whole-alignment run\n";
	printf "%12s %10s %12s %12s\n", 'distance', 'n', 'max', 'rms';
	for my $bucket (0..$#edge) {
	    my ($lo, $hi) = ($edge[$bucket], $bucket < $#edge ? $edge[$bucket+1] - 1 : 1e9);
	    my @e = map { @{$error->{$series}{$_} // []} } grep { $_ >= $lo && $_ <= $hi } @d;
	    next unless @e;
	    printf "%12s %10d %12.3e %12.3e\n", ($lo == $hi ? $lo : "$lo-" . ($hi > 1e8 ? '' : $hi)),
		scalar @e, max (@e), rms (@e);
	}
	reach ($error->{$series});
    }
    for my $series (sort keys %$disagree) {
	print "\n$series: columns whose most likely label differs from the whole-alignment run\n";
	printf "%12s %10s %10s %10s\n", 'distance', 'columns', 'differ', 'fraction';
	for my $bucket (0..$#edge) {
	    my ($lo, $hi) = ($edge[$bucket], $bucket < $#edge ? $edge[$bucket+1] - 1 : 1e9);
	    my @k = grep { $_ >= $lo && $_ <= $hi } sort { $a <=> $b } keys %{$total->{$series}};
	    next unless @k;
	    my $n = sum (map { $total->{$series}{$_} } @k);
	    my $bad = sum (0, map { $disagree->{$series}{$_} // 0 } @k);
	    printf "%12s %10d %10d %10.4f\n", ($lo == $hi ? $lo : "$lo-" . ($hi > 1e8 ? '' : $hi)), $n, $bad, $bad / $n;
	}
    }
}

# How far the boundary effect reaches: the largest distance at which any
# sample still differs by more than each tolerance, which is the context a
# window must have on each side for the error to be below that tolerance
# everywhere. The number of cuts it is a maximum over is small, so it is a
# sample, not a bound; the second column counts the samples over tolerance.
sub reach {
    my ($byd) = @_;
    print "  reach of the boundary effect: the largest distance still over a tolerance\n";
    printf "  %12s %10s %12s\n", 'tolerance', 'over it', 'largest d';
    for my $eps (0.1, 0.03, 0.01, 0.003, 0.001) {
	my @over = grep { max (@{$byd->{$_}}) > $eps } keys %$byd;
	printf "  %12s %10d %12s\n", $eps, scalar (grep { $_ > $eps } map { @{$byd->{$_}} } keys %$byd),
	    @over ? max (@over) : '-';
    }
}

sub distances {
    my ($error, $total) = @_;
    my %d;
    for my $s (keys %$error) { $d{$_} = 1 for keys %{$error->{$s}} }
    for my $s (keys %$total) { $d{$_} = 1 for keys %{$total->{$s}} }
    return keys %d;
}

sub rms { my @e = @_; return 0 unless @e; return sqrt (sum (map { $_ * $_ } @e) / @e) }

# ---------------------------------------------------------------------------
# Running xrate on a slice of the alignment

sub run_piece {
    my ($name, $start, $len) = @_;
    my $dir = "$out/$name";
    make_path ($dir);
    write_slice ($aln, $start, $len, "$dir/in.stk");
    my $cmd = "$xrate -g $grammar -wig $dir/out.wig $extra $dir/in.stk > $dir/out.stk 2> $dir/err";
    print "# $cmd\n" unless $quiet;
    my $t = time;
    system ($cmd) == 0 or die "Failed ($?): $cmd\nSee $dir/err\n";
    printf "#   %d columns in %.1f s\n", $len, time - $t unless $quiet;
    my $result = read_result ("$dir/out.stk", "$dir/out.wig");
    @$result{qw(start len)} = ($start, $len);
    # base pairs are reported in the piece's own columns: shift them to the
    # whole alignment's
    if ($start) {
	my %shifted;
	for my $key (keys %{$result->{pairs}}) {
	    my ($i, $j) = split /:/, $key;
	    $shifted{($i + $start) . ':' . ($j + $start)} = $result->{pairs}{$key};
	}
	$result->{pairs} = \%shifted;
    }
    rescale ($result) if $rescale && defined $whole;
    return $result;
}

# xrate normalizes posterior probabilities by a total likelihood computed in
# integer log-probability units, so two runs on different numbers of columns
# can differ by a constant factor of up to about 1.5% in every posterior
# (measured: constant to six decimal places along 18,000 columns). --rescale
# divides a piece's values by the median of its ratio to the whole-alignment
# run, so that what is left is the part of the difference that varies along
# the alignment. The median is taken over every column (or pair) the piece
# and the reference have in common, so the few columns near the boundary that
# really do differ cannot move it.
sub rescale {
    my ($piece) = @_;
    for my $track (keys %{$piece->{values}}) {
	next unless $whole->{values}{$track};
	my $ref = $whole->{values}{$track};
	my $v = $piece->{values}{$track};
	# only columns where the reference value is a decent fraction of the
	# track's range: the ratio at a column whose value is near zero says
	# nothing, and would only add noise to the median
	my $floor = 0.01 * max (map { $ref->[$piece->{start} + $_] } 0..$#$v);
	my @r = map { $ref->[$piece->{start} + $_] > $floor ? $v->[$_] / $ref->[$piece->{start} + $_] : () } 0..$#$v;
	my $f = median (@r) or next;
	$piece->{scale}{$track} = $f;
	$_ /= $f for @$v;
    }
    if ($pair_match && keys %{$piece->{pairs}}) {
	my @r = map { ($whole->{pairs}{$_} // 0) > 1e-6 ? $piece->{pairs}{$_} / $whole->{pairs}{$_} : () }
	    keys %{$piece->{pairs}};
	if (my $f = median (@r)) {
	    $piece->{scale}{'base pairs'} = $f;
	    $piece->{pairs}{$_} /= $f for keys %{$piece->{pairs}};
	}
    }
    printf "#   rescaled by %s\n", join (' ', map { sprintf '%s %.5f', $_, $piece->{scale}{$_} } sort keys %{$piece->{scale} // {}})
	unless $quiet || !$piece->{scale};
}

sub median {
    my @x = sort { $a <=> $b } @_;
    return 0 unless @x;
    return @x % 2 ? $x[$#x / 2] : ($x[@x / 2 - 1] + $x[@x / 2]) / 2;
}

# ---------------------------------------------------------------------------
# Stockholm and xrate output

sub read_stockholm {
    my ($file) = @_;
    open my $fh, '<', $file or die "Can't read $file: $!\n";
    my (%seq, %gc, @names, $tree);
    while (<$fh>) {
	chomp;
	last if /^\/\//;
	next if /^#\s*STOCKHOLM/ || /^\s*$/;
	if (/^#=GF\s+NH\s+(.*)$/) { $tree = $1; next }
	if (/^#=GC\s+(\S+)\s+(\S+)$/) { $gc{$1} .= $2; next }
	next if /^#/;
	my ($name, $s) = /^(\S+)\s+(\S+)$/ or next;
	push @names, $name unless exists $seq{$name};
	$seq{$name} .= $s;
    }
    close $fh;
    die "No sequences in $file\n" unless @names;
    my $columns = length $seq{$names[0]};
    length $seq{$_} == $columns or die "$file: row $_ has " . length ($seq{$_}) . " columns, not $columns\n" for @names;
    return { tree => $tree, names => \@names, seq => \%seq, gc => \%gc, columns => $columns };
}

sub write_slice {
    my ($a, $start, $len, $file) = @_;
    open my $fh, '>', $file or die "Can't write $file: $!\n";
    print $fh "# STOCKHOLM 1.0\n";
    print $fh "#=GF NH $a->{tree}\n" if defined $a->{tree};
    print $fh "$_ ", substr ($a->{seq}{$_}, $start, $len), "\n" for @{$a->{names}};
    close $fh;
}

# The per-column outputs of one run: #=GC rows, wiggle tracks, and the
# posterior probability of each base pair (from the -pp GFF lines).
sub read_result {
    my ($stk, $wig) = @_;
    my (%rows, %pairs);
    open my $fh, '<', $stk or die "Can't read $stk: $!\n";
    while (<$fh>) {
	chomp;
	last if /^\/\//;
	if (/^#=GC\s+(\S+)\s+(\S+)$/) { $rows{$1} .= $2; next }
	if ($pair_match && /^#=GF\s+GFF\s+(.*)$/) {
	    my @f = split /\t/, $1;
	    next unless @f >= 9;
	    my ($type, $from, $to) = @f[2,3,4];
	    next unless $pair_match->($type) && $to > $from;
	    my ($lg) = $f[8] =~ /lgPost=([-\d.e+]+)/;
	    $lg //= $f[5];
	    next unless defined $lg && $lg =~ /^[-\d.e+]+$/i;
	    # 0-based columns; probabilities of states pairing the same
	    # columns add up (as the plugin does)
	    $pairs{($from - 1) . ':' . ($to - 1)} += 2 ** $lg;
	}
    }
    close $fh;
    $_ > 1 and $_ = 1 for values %pairs;
    my %values;
    if (-e $wig) {
	open my $w, '<', $wig or die "Can't read $wig: $!\n";
	my $track;
	while (<$w>) {
	    if (/^track\b.*\bname=(\S+)/) { $track = $1; next }
	    next if /^fixedStep/ || /^\s*$/;
	    push @{$values{$track}}, 0 + $_ if defined $track;
	}
	close $w;
    }
    return { rows => \%rows, values => \%values, pairs => \%pairs };
}
