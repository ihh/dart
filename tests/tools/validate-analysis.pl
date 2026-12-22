#!/usr/bin/env perl
# Validates the analysis grammars (grammars/analyses/) by simulation: each
# analysis simulates alignments from its grammar with known parameters
# (xrate --simulate), runs the analysis on them as an application would
# (training, then annotation), and measures how well the truth is recovered.
#
# Usage: validate-analysis.pl [options] ANALYSIS...
#
# ANALYSIS is one of: conservation-acceleration, dnds-m0, dnds-classes,
# lineage-acceleration, or all.
#
# Options:
#   --xrate CMD    how to run xrate (default: bin/xrate)
#   --out DIR      directory for the files of each run (default: a new
#                  directory under the system's temporary directory)
#   --size S       small (the regression test: seconds) or large (the
#                  validation reported in doc/grammars.md); default small
#   --tree FILE    Newick tree to simulate on (default: tests/data/tree12.nh,
#                  12 taxa; small runs of the codon analyses use
#                  tests/data/tree4.nh)
#   --columns N    alignment length in columns (codon analyses: codons)
#   --seed N       random number seed (default 1)
#   --check        compare the measures with the thresholds stored here,
#                  print "N checks, M failed", and exit 1 if any failed
#
# Runs in the top-level directory of the repository. Prints the commands,
# their run times and the measures of recovery.

use strict;
use warnings;
use FindBin;
use Cwd qw(abs_path);
use File::Path qw(make_path);
use File::Temp qw(tempdir);
use Getopt::Long;
use POSIX ();
use Time::HiRes qw(time);

my $root = abs_path ("$FindBin::Bin/../..");
chdir $root or die "Can't cd to $root: $!\n";

my ($xrate, $out, $size, $tree, $columns, $seed, $check) = ('bin/xrate', undef, 'small', undef, undef, 1, 0);
GetOptions ('xrate=s' => \$xrate, 'out=s' => \$out, 'size=s' => \$size, 'tree=s' => \$tree,
	    'columns=i' => \$columns, 'seed=i' => \$seed, 'check' => \$check)
    or die "Usage: $0 [--xrate CMD] [--out DIR] [--size small|large] [--tree FILE] [--columns N] [--seed N] [--check] ANALYSIS...\n";
die "--size must be small or large\n" unless $size =~ /^(small|large)$/;
my %analysis = ('conservation-acceleration' => \&conservation_acceleration,
		'dnds-m0' => \&dnds_m0,
		'dnds-classes' => \&dnds_classes,
		'lineage-acceleration' => \&lineage_acceleration);
my @analyses = map { $_ eq 'all' ? sort keys %analysis : $_ } @ARGV;
die "Usage: $0 [options] ANALYSIS... (one of: all ", join (' ', sort keys %analysis), ")\n" unless @analyses;
for (@analyses) { die "Unknown analysis: $_\n" unless $analysis{$_} }

$out //= tempdir ('validate-analysis-XXXXXX', TMPDIR => 1);
make_path ($out);
my ($checks, $failed) = (0, 0);

for my $name (@analyses) {
    my $dir = "$out/$name";
    make_path ($dir);
    print "=== $name ($size", ($check ? ', checking' : ''), ") in $dir\n";
    $analysis{$name}->($dir);
}
if ($check) {
    print "# $checks checks, $failed failed\n";
    exit ($failed ? 1 : 0);
}
exit 0;

# ---------------------------------------------------------------------------
# Conserved and accelerated regions

sub conservation_acceleration {
    my ($dir) = @_;
    my $grammar = 'grammars/analyses/conservation-acceleration.eg';
    my $n = $columns // ($size eq 'small' ? 1000 : 5000);
    my $t = $tree // 'tests/data/tree12.nh';
    # the true transition probabilities differ from the grammar's starting values
    my %truth = (PI_A => .3, PI_C => .2, PI_G => .2, PI_T => .3, KAPPA => 4, MU => 1,
		 STAY => .97, EXPECTED_LENGTH => $n);
    my @q = (.1, .2, .4, .2, .1);

    # simulate
    write_file ("$dir/true.eg", set_params (set_defines (read_file ($grammar), %truth), map { ("q$_" => $q[$_ - 1]) } 1..5));
    xrate ("-g $dir/true.eg -sim $t -rndseed $seed -simmin $n -simmax $n", "$dir/sim.stk");
    my $true_rate = gc_rows ("$dir/sim.stk")->{RATE};
    strip_annotation ("$dir/sim.stk", "$dir/input.stk");

    # stage 1: the neutral model
    xrate ("-g grammars/analyses/neutral-hky85.eg -t $dir/neutral.eg -noa $dir/input.stk");
    my %neutral = %{grammar_params ("$dir/neutral.eg")};
    printf "neutral model: mu %.3g kappa %.3g pi %.3g %.3g %.3g %.3g (true: 1, 4, .3 .2 .2 .3)\n",
	@neutral{qw(mu kappa piA piC piG piT)};

    # stage 2: train the phylo-HMM and annotate
    my %defines = (PI_A => $neutral{piA}, PI_C => $neutral{piC}, PI_G => $neutral{piG}, PI_T => $neutral{piT},
		   KAPPA => $neutral{kappa}, MU => $neutral{mu});
    write_file ("$dir/analysis.eg", set_defines (read_file ($grammar), %defines));
    xrate ("-g $dir/analysis.eg -t $dir/trained.eg -wig $dir/tracks.wig $dir/input.stk", "$dir/annotated.stk");
    my %trained = %{grammar_params ("$dir/trained.eg")};
    printf "trained: stay %.3g (true %g), q %s (true %s)\n",
	$trained{stay}, $truth{STAY}, join (' ', map (sprintf ('%.3g', $trained{"q$_"}), 1..5)), "@q";

    my $rate = gc_rows ("$dir/annotated.stk")->{RATE};
    my %group = (1 => 'C', 2 => 'C', 3 => 'N', 4 => 'A', 5 => 'A');
    my $class_accuracy = accuracy ($true_rate, $rate);
    my $group_accuracy = accuracy ($true_rate, $rate, \%group);
    confusion ($true_rate, $rate, "true class (rows) vs most likely class (columns)");
    confusion ($true_rate, $rate, "conserved/neutral/accelerated", \%group);
    printf "class accuracy %.3f; conserved/neutral/accelerated accuracy %.3f\n", $class_accuracy, $group_accuracy;

    my $wig = wiggles ("$dir/tracks.wig");
    my %true_group = (1 => 'C', 2 => 'C', 3 => 'N', 4 => 'A', 5 => 'A');
    for my $track (qw(Conserved Accelerated MeanRate)) {
	print "mean $track by true class:",
	    join ('', map { my $c = $_; sprintf (" %s %.3f", $c, mean_where ($wig->{$track}, $true_rate, sub { $_[0] eq $c })) } 1..5), "\n";
    }
    my $auc_c = auc ($wig->{Conserved}, $true_rate, sub { $true_group{$_[0]} eq 'C' });
    my $auc_a = auc ($wig->{Accelerated}, $true_rate, sub { $true_group{$_[0]} eq 'A' });
    printf "AUC of Conserved for the conserved classes %.3f; of Accelerated for the accelerated classes %.3f\n", $auc_c, $auc_a;

    # with the true neutral model, for comparison
    if ($size eq 'large') {
	write_file ("$dir/oracle.eg", set_defines (read_file ($grammar), %truth, STAY => .98, EXPECTED_LENGTH => 1000));
	xrate ("-g $dir/oracle.eg -t $dir/oracle-trained.eg -wig $dir/oracle.wig $dir/input.stk", "$dir/oracle.stk");
	my $oracle_rate = gc_rows ("$dir/oracle.stk")->{RATE};
	printf "with the true neutral model: class accuracy %.3f; conserved/neutral/accelerated accuracy %.3f\n",
	    accuracy ($true_rate, $oracle_rate), accuracy ($true_rate, $oracle_rate, \%group);
    }

    check ('conserved/neutral/accelerated accuracy', $group_accuracy, '>=', .9);
    check ('AUC of Conserved', $auc_c, '>=', .95);
    check ('AUC of Accelerated', $auc_a, '>=', .95);
}

# ---------------------------------------------------------------------------
# dN/dS: M0, with the likelihood-ratio test against omega = 1

sub dnds_m0 {
    my ($dir) = @_;
    my $grammar = 'grammars/analyses/dnds-m0.eg';
    my $n = $columns // ($size eq 'small' ? 150 : 500);  # codons
    my $t = $tree // ($size eq 'small' ? 'tests/data/tree4.nh' : 'tests/data/tree12.nh');
    my @omegas = $size eq 'small' ? (0.3) : (0.2, 1, 2);
    for my $omega (@omegas) {
	my $sub = "$dir/omega$omega";
	make_path ($sub);
	my %truth = (RS => 15, OMEGA => $omega, KAPPA => 2.5, EXPECTED_LENGTH => $n);
	my $pi = codon_frequencies ();
	write_file ("$sub/true.eg", set_defines (read_file ($grammar), %truth));
	xrate ("-g $sub/true.eg -x $sub/true-expanded.eg -noa", undef, '/dev/null');
	write_file ("$sub/true-expanded.eg", set_params (read_file ("$sub/true-expanded.eg"), %$pi));
	xrate ("-g $sub/true-expanded.eg -sim $t -rndseed $seed -simmin " . 3 * $n . " -simmax " . 3 * $n, "$sub/sim.stk");

	# the null model first, then the alternative, starting from the null
	# model's trained values (so that its likelihood cannot be lower)
	my %result;
	for my $model ('null', 'alternative') {
	    my %defines = (NULL_MODEL => ($model eq 'null' ? 1 : 0));
	    %defines = (%defines, OMEGA => 1, RS => $result{null}{Rs}, KAPPA => $result{null}{kappa}) if $model eq 'alternative';
	    write_file ("$sub/$model.eg", set_defines (read_file ($grammar), %defines));
	    xrate ("-g $sub/$model.eg -t $sub/$model-trained.eg -mi 1e-5 -s $sub/sim.stk", "$sub/$model.stk");
	    my ($bits) = read_file ("$sub/$model.stk") =~ /^#=GF SC_sum_\S+\s+(\S+) bits/m
		or die "No SC_sum line in $sub/$model.stk\n";
	    $result{$model} = { %{grammar_params ("$sub/$model-trained.eg")}, bits => $bits };
	}
	my $alt = $result{alternative};
	my $omega_hat = $alt->{Rn} / $alt->{Rs};
	my $lrt = 2 * log (2) * ($alt->{bits} - $result{null}{bits});
	my $p = $lrt > 0 ? POSIX::erfc (sqrt ($lrt / 2)) : 1;
	my $pi_error = 0;
	$pi_error += abs ($alt->{$_} - $pi->{$_}) / $pi->{$_} for keys %$pi;
	$pi_error /= keys %$pi;
	printf "true omega %g: omega %.3f, kappa %.3f (true 2.5), Rs %.3f (true 15); log-likelihoods %.2f and %.2f bits (omega = 1); LRT %.2f, p = %.3g; codon frequencies' mean relative error %.3f\n",
	    $omega, $omega_hat, $alt->{kappa}, $alt->{Rs}, $alt->{bits}, $result{null}{bits}, $lrt, $p, $pi_error;
	# a small alignment (150 codons of 4 sequences) has few substitutions:
	# its estimates of omega vary by about 0.1 between seeds
	my $tolerance = $size eq 'small' ? .5 : .25;
	if ($omega != 1) {
	    check ("omega (true $omega) relative error", abs ($omega_hat / $omega - 1), '<=', $tolerance);
	    check ("LRT statistic (true omega $omega)", $lrt, '>=', 3.84);
	}
	check ('kappa (true 2.5) relative error', abs ($alt->{kappa} / 2.5 - 1), '<=', $tolerance);
	check ('null log-likelihood <= alternative', $alt->{bits} - $result{null}{bits}, '>=', -0.01);
    }
}

# Codon frequencies for simulations: products of base frequencies that
# differ between codon positions, normalized over the 61 sense codons.
sub codon_frequencies {
    my @base = qw(a c g t);
    my @freq = ({a => .3, c => .2, g => .3, t => .2}, {a => .3, c => .25, g => .2, t => .25}, {a => .2, c => .3, g => .3, t => .2});
    my %stop = map { $_ => 1 } qw(taa tag tga);
    my %pi;
    for my $x (@base) { for my $y (@base) { for my $z (@base) {
	next if $stop{"$x$y$z"};
	$pi{"pi_$x$y$z"} = $freq[0]{$x} * $freq[1]{$y} * $freq[2]{$z};
    } } }
    # Sum in sorted key order: Perl randomizes hash order per process, and
    # floating-point addition is not associative, so summing over values
    # directly makes the normalized frequencies differ in the last place
    # between runs and the suite useless as a bit-exactness oracle.
    my $total = 0;
    $total += $pi{$_} for sort keys %pi;
    $_ /= $total for values %pi;
    return \%pi;
}
# ---------------------------------------------------------------------------
# dN/dS along the sequence: omega classes

sub dnds_classes {
    my ($dir) = @_;
    my $grammar = 'grammars/analyses/dnds-classes.eg';
    my $n = $columns // ($size eq 'small' ? 200 : 1000);  # codons
    my $t = $tree // ($size eq 'small' ? 'tests/data/tree4.nh' : 'tests/data/tree12.nh');
    my @omega = (0.05, 0.2, 0.5, 1, 2, 5);

    # simulate
    # the true transition probabilities differ from the grammar's starting values
    my %truth = (RS => 15, KAPPA => 2.5, STAY => .97, EXPECTED_LENGTH => $n);
    my @q = (.3, .3, .15, .1, .1, .05);
    write_file ("$dir/true.eg", set_params (set_defines (read_file ($grammar), %truth), map { ("q$_" => $q[$_ - 1]) } 1..6));
    xrate ("-g $dir/true.eg -x $dir/true-expanded.eg -noa", undef, '/dev/null');
    write_file ("$dir/true-expanded.eg", set_params (read_file ("$dir/true-expanded.eg"), %{codon_frequencies ()}));
    xrate ("-g $dir/true-expanded.eg -sim $t -rndseed $seed -simmin " . 3 * $n . " -simmax " . 3 * $n, "$dir/sim.stk");
    my $true_class = gc_rows ("$dir/sim.stk")->{OMEGA};
    strip_annotation ("$dir/sim.stk", "$dir/input.stk");

    # stage 1: M0, for Rs and kappa
    xrate ("-g grammars/analyses/dnds-m0.eg -t $dir/m0.eg -mi 1e-5 -noa $dir/input.stk");
    my %m0 = %{grammar_params ("$dir/m0.eg")};
    printf "M0: omega %.3f, kappa %.3f (true 2.5), Rs %.3f (true 15)\n", $m0{Rn} / $m0{Rs}, $m0{kappa}, $m0{Rs};

    # stage 2: train the transition probabilities, and annotate
    write_file ("$dir/analysis.eg", set_defines (read_file ($grammar), RS => $m0{Rs}, KAPPA => $m0{kappa}));
    xrate ("-g $dir/analysis.eg -t $dir/trained.eg -mr 10 -wig $dir/tracks.wig $dir/input.stk", "$dir/annotated.stk");
    my %trained = %{grammar_params ("$dir/trained.eg")};
    printf "trained: stay %.3g (true %g), q %s (true %s)\n",
	$trained{stay}, $truth{STAY}, join (' ', map (sprintf ('%.3g', $trained{"q$_"}), 1..6)), "@q";

    # compare, one codon at a time
    my $class = gc_rows ("$dir/annotated.stk")->{OMEGA};
    my $true_codon = join ('', map { substr ($true_class, 3 * $_, 1) } 0 .. $n - 1);
    my $codon = join ('', map { substr ($class, 3 * $_, 1) } 0 .. $n - 1);
    my %group = (1 => 'P', 2 => 'P', 3 => 'P', 4 => 'N', 5 => 'S', 6 => 'S');  # purifying, neutral, positive
    confusion ($true_codon, $codon, "true class (rows) vs most likely class (columns), codons");
    confusion ($true_codon, $codon, "purifying (omega < 1), neutral, positive selection (omega > 1)", \%group);
    my $class_accuracy = accuracy ($true_codon, $codon);
    my $group_accuracy = accuracy ($true_codon, $codon, \%group);
    printf "class accuracy %.3f; purifying/neutral/positive accuracy %.3f\n", $class_accuracy, $group_accuracy;

    my $wig = wiggles ("$dir/tracks.wig");
    my %codon_wig = map { my $track = $_; ($track => [map { $wig->{$track}[3 * $_] } 0 .. $n - 1]) } keys %$wig;
    for my $track (qw(MeanOmega Positive)) {
	print "mean $track by true class:",
	    join ('', map { my $c = $_; sprintf (" %s %.3f", $c, mean_where ($codon_wig{$track}, $true_codon, sub { $_[0] eq $c })) } 1..6), "\n";
    }
    my $auc = auc ($codon_wig{Positive}, $true_codon, sub { $_[0] >= 5 });
    my @log_true = map { log ($omega[substr ($true_codon, $_, 1) - 1]) } 0 .. $n - 1;
    my @log_mean = map { log ($_) } @{$codon_wig{MeanOmega}};
    my $r = correlation (\@log_true, \@log_mean);
    printf "AUC of Positive for codons with omega > 1 %.3f; correlation of log MeanOmega with log true omega %.3f\n", $auc, $r;

    check ('purifying/neutral/positive accuracy', $group_accuracy, '>=', .7);
    check ('AUC of Positive', $auc, '>=', .9);
    check ('correlation of log omega', $r, '>=', .8);
}

sub correlation {
    my ($x, $y) = @_;
    my $n = @$x;
    my ($mx, $my) = (0, 0);
    $mx += $_ / $n for @$x;
    $my += $_ / $n for @$y;
    my ($sxy, $sxx, $syy) = (0, 0, 0);
    for my $i (0 .. $n - 1) {
	$sxy += ($x->[$i] - $mx) * ($y->[$i] - $my);
	$sxx += ($x->[$i] - $mx) ** 2;
	$syy += ($y->[$i] - $my) ** 2;
    }
    return $sxx && $syy ? $sxy / sqrt ($sxx * $syy) : 'nan';
}
# ---------------------------------------------------------------------------
# Lineage-specific acceleration

sub lineage_acceleration {
    my ($dir) = @_;
    my $grammar = 'grammars/analyses/lineage-acceleration.eg';
    my $n = $columns // ($size eq 'small' ? 1000 : 5000);
    my $t = $tree // 'tests/data/tree12.nh';
    my %truth = (PI_A => .3, PI_C => .2, PI_G => .2, PI_T => .3, KAPPA => 4, MU => 1,
		 QC => .35, QN => .45, QA => .2, STAY => .97, EXPECTED_LENGTH => $n);

    # simulate
    write_file ("$dir/true.eg", set_defines (read_file ($grammar), %truth));
    xrate ("-g $dir/true.eg -sim $t -rndseed $seed -simmin $n -simmax $n", "$dir/sim.stk");
    my ($true_class, $true_branch) = lineage_labels ("$dir/sim.stk");
    strip_annotation ("$dir/sim.stk", "$dir/input.stk");

    # stage 1: the neutral model
    xrate ("-g grammars/analyses/neutral-hky85.eg -t $dir/neutral.eg -noa $dir/input.stk");
    my %neutral = %{grammar_params ("$dir/neutral.eg")};
    printf "neutral model: mu %.3g kappa %.3g pi %.3g %.3g %.3g %.3g (true: 1, 4, .3 .2 .2 .3)\n",
	@neutral{qw(mu kappa piA piC piG piT)};

    # stage 2: train the phylo-HMM and annotate
    my %defines = (PI_A => $neutral{piA}, PI_C => $neutral{piC}, PI_G => $neutral{piG}, PI_T => $neutral{piT},
		   KAPPA => $neutral{kappa}, MU => $neutral{mu});
    write_file ("$dir/analysis.eg", set_defines (read_file ($grammar), %defines));
    xrate ("-g $dir/analysis.eg -t $dir/trained.eg -wig $dir/tracks.wig $dir/input.stk", "$dir/annotated.stk");
    my %trained = %{grammar_params ("$dir/trained.eg")};
    my $qa = 0;
    $qa += $trained{$_} for grep { /^q_A_/ } keys %trained;
    printf "trained: stay %.3g (true %g), q_C %.3g q_N %.3g q_A (total) %.3g (true %g %g %g)\n",
	$trained{stay}, $truth{STAY}, $trained{q_C}, $trained{q_N}, $qa, @truth{qw(QC QN QA)};

    my ($class, $branch) = lineage_labels ("$dir/annotated.stk");
    confusion ($true_class, $class, "true state (rows) vs most likely state (columns): conserved, neutral, accelerated");
    my $class_accuracy = accuracy ($true_class, $class);
    my @accelerated = grep { substr ($true_class, $_, 1) eq 'a' } 0 .. $n - 1;
    my @called = grep { substr ($class, $_, 1) eq 'a' } 0 .. $n - 1;
    my $sensitivity = @accelerated ? (grep { substr ($class, $_, 1) eq 'a' } @accelerated) / @accelerated : 0;
    my $branch_right = @accelerated ? (grep { $branch->[$_] eq $true_branch->[$_] } @accelerated) / @accelerated : 0;
    my $precision = @called ? (grep { substr ($true_class, $_, 1) eq 'a' } @called) / @called : 0;
    my %true_branches;
    ++$true_branches{$true_branch->[$_]} for @accelerated;
    printf "accelerated columns: %d true (on %d branches: %s), %d called; sensitivity %.3f, precision %.3f, right branch %.3f\n",
	scalar (@accelerated), scalar (keys %true_branches),
	join (' ', map ("$_:$true_branches{$_}", sort keys %true_branches)), scalar (@called), $sensitivity, $precision, $branch_right;
    print "right branch, by true branch:", join ('', map {
	my $node = $_;
	my @cols = grep { $true_branch->[$_] eq $node } @accelerated;
	sprintf (" %s %.2f", $node, (grep { $branch->[$_] eq $node } @cols) / @cols) } sort keys %true_branches), "\n";
    printf "state accuracy %.3f\n", $class_accuracy;

    my $wig = wiggles ("$dir/tracks.wig");
    my $auc = auc ($wig->{Accelerated}, $true_class, sub { $_[0] eq 'a' });
    my $branch_post = 0;
    $branch_post += $wig->{"ACC_$true_branch->[$_]"}[$_] / @accelerated for @accelerated;
    printf "AUC of Accelerated for accelerated columns %.3f; mean posterior probability of the true branch in accelerated columns %.3f\n",
	$auc, $branch_post;

    check ('state accuracy', $class_accuracy, '>=', .85);
    check ('AUC of Accelerated', $auc, '>=', .9);
    check ('accelerated columns assigned to the right branch', $branch_right, '>=', .5);
}

# The CLASS row of a lineage-acceleration alignment, and an array of the
# accelerated branch of each column ('' if none), from the ACC_NODE rows.
sub lineage_labels {
    my ($file) = @_;
    my $gc = gc_rows ($file);
    my $class = $gc->{CLASS} // die "No CLASS row in $file\n";
    my @branch = ('') x length $class;
    for my $row (grep { /^ACC_/ } keys %$gc) {
	my $node = $row =~ s/^ACC_//r;
	for my $i (0 .. length ($class) - 1) {
	    $branch[$i] = $node if substr ($gc->{$row}, $i, 1) eq '1';
	}
    }
    return ($class, \@branch);
}

# ---------------------------------------------------------------------------
# Running xrate

# Runs xrate with ARGS, sending standard output to STDOUT_FILE (or
# discarding it), and prints the command and its run time.
sub xrate {
    my ($args, $stdout_file, $stdin) = @_;
    $stdout_file //= '/dev/null';
    my $stderr_file = $stdout_file eq '/dev/null' ? "$out/last.stderr" : "$stdout_file.stderr";
    my $command = "$xrate $args > $stdout_file 2> $stderr_file" . (defined $stdin ? " < $stdin" : '');
    my $start = time;
    system ('/bin/sh', '-c', $command);
    my $elapsed = time - $start;
    die "Command failed: $command\n", tail ($stderr_file, 10) if $? != 0;
    printf "%.2fs  xrate %s\n", $elapsed, $args;
    return $elapsed;
}

sub check {
    my ($what, $value, $op, $threshold) = @_;
    return unless $check;
    ++$checks;
    my $ok = $op eq '>=' ? $value >= $threshold : $op eq '<=' ? $value <= $threshold : die "bad operator $op";
    ++$failed unless $ok;
    printf "check %s: %.4g %s %.4g %s\n", $what, $value, $op, $threshold, $ok ? 'ok' : 'FAILED';
}

# ---------------------------------------------------------------------------
# Grammars

# Replaces the values of (&define NAME VALUE) forms.
sub set_defines {
    my ($text, %value) = @_;
    for my $name (keys %value) {
	$text =~ s/\(&define\s+\Q$name\E\s+[^\s()]+\)/(&define $name $value{$name})/
	    or die "No (&define $name ...) in the grammar\n";
    }
    return $text;
}

# Replaces the values of parameters, written (NAME VALUE), in a grammar.
sub set_params {
    my ($text, %value) = @_;
    for my $name (keys %value) {
	$text =~ s/\(\Q$name\E\s+[^\s()]+\)/($name $value{$name})/
	    or die "No parameter $name in the grammar\n";
    }
    return $text;
}

# Returns a reference to a hash of the parameters (name => value) in the
# parameter blocks of a grammar file, such as one written by xrate -t.
sub grammar_params {
    my ($file) = @_;
    my %param;
    my $visit;
    $visit = sub {
	my ($sexpr) = @_;
	return unless ref $sexpr;
	if (@$sexpr && !ref $sexpr->[0] && $sexpr->[0] =~ /^(pgroup|const-pgroup|rate|const-rate|params|const)$/) {
	    for my $entry (@$sexpr[1..$#$sexpr]) {
		next unless ref $entry;
		for my $pair (ref $entry->[0] ? @$entry : ($entry)) {
		    $param{$pair->[0]} = $pair->[1] if ref $pair && @$pair == 2 && !ref $pair->[1];
		}
	    }
	    return;
	}
	return if @$sexpr && !ref $sexpr->[0] && $sexpr->[0] =~ /^(expected-counts|pseudocounts)$/;
	$visit->($_) for @$sexpr;
    };
    $visit->(parse_sexpr (read_file ($file)));
    return \%param;
}

# Parses S-expressions into nested array references (the whole text is a list).
sub parse_sexpr {
    my ($text) = @_;
    $text =~ s/;[^\n]*//g;
    my @stack = ([]);
    while ($text =~ /\G\s*(?:(\()|(\))|("(?:[^"\\]|\\.)*"|[^\s()";]+))/gc) {
	if (defined $1) { push @stack, [] }
	elsif (defined $2) { my $list = pop @stack; die "Unbalanced parentheses\n" unless @stack; push @{$stack[-1]}, $list }
	else { push @{$stack[-1]}, $3 }
    }
    die "Unbalanced parentheses\n" unless @stack == 1;
    return $stack[0];
}

# ---------------------------------------------------------------------------
# Alignments and tracks

# Returns a reference to a hash of the #=GC rows of a Stockholm file.
sub gc_rows {
    my ($file) = @_;
    my %row;
    for (split /\n/, read_file ($file)) {
	$row{$1} .= $2 if /^#=GC\s+(\S+)\s+(\S+)/;
    }
    return \%row;
}

# Copies a Stockholm file without its #=GC lines.
sub strip_annotation {
    my ($in, $out_file) = @_;
    write_file ($out_file, join ('', grep { !/^#=GC/ } split /^/, read_file ($in)));
}

# Returns a reference to a hash of the wiggle tracks (name => [values]) of
# a file holding one alignment's tracks.
sub wiggles {
    my ($file) = @_;
    my (%track, $name);
    for (split /\n/, read_file ($file)) {
	if (/^track .*name=(\S+)/) { $name = $1 }
	elsif (/^[-\d.eE+]+$/ && defined $name) { push @{$track{$name}}, $_ }
    }
    return \%track;
}

# The fraction of positions at which two strings agree, optionally after
# mapping their characters through a hash.
sub accuracy {
    my ($truth, $pred, $map) = @_;
    die "Lengths differ: ", length ($truth), " and ", length ($pred), "\n" unless length ($truth) == length ($pred);
    my $agree = 0;
    for my $i (0 .. length ($truth) - 1) {
	my ($t, $p) = (substr ($truth, $i, 1), substr ($pred, $i, 1));
	($t, $p) = ($map->{$t} // $t, $map->{$p} // $p) if $map;
	++$agree if $t eq $p;
    }
    return $agree / length $truth;
}

# Prints a confusion matrix of two strings.
sub confusion {
    my ($truth, $pred, $title, $map) = @_;
    my (%count, %label);
    for my $i (0 .. length ($truth) - 1) {
	my ($t, $p) = (substr ($truth, $i, 1), substr ($pred, $i, 1));
	($t, $p) = ($map->{$t} // $t, $map->{$p} // $p) if $map;
	++$count{$t}{$p};
	$label{$t} = $label{$p} = 1;
    }
    my @labels = sort keys %label;
    print "$title:\n", join ('', map (sprintf ('%7s', $_), '', @labels)), "\n";
    for my $t (@labels) {
	print join ('', map (sprintf ('%7s', $_), $t, map ($count{$t}{$_} // 0, @labels))), "\n";
    }
}

# The mean of the values at the positions where the predicate holds for
# the character of a string.
sub mean_where {
    my ($values, $labels, $pred) = @_;
    my ($sum, $n) = (0, 0);
    for my $i (0 .. $#$values) {
	next unless $pred->(substr ($labels, $i, 1));
	$sum += $values->[$i];
	++$n;
    }
    return $n ? $sum / $n : 'nan';
}

# The area under the ROC curve of the values as a predictor of the positions
# where the predicate holds (the probability that a random positive scores
# higher than a random negative, counting ties as half).
sub auc {
    my ($values, $labels, $pred) = @_;
    my @pairs = sort { $a->[0] <=> $b->[0] } map { [$values->[$_], $pred->(substr ($labels, $_, 1)) ? 1 : 0] } 0 .. $#$values;
    my ($pos, $neg, $rank_sum) = (0, 0, 0);
    my $i = 0;
    while ($i < @pairs) {
	my $j = $i;
	++$j while $j + 1 < @pairs && $pairs[$j + 1][0] == $pairs[$i][0];
	my $mean_rank = ($i + $j) / 2 + 1;
	for my $k ($i .. $j) {
	    if ($pairs[$k][1]) { ++$pos; $rank_sum += $mean_rank } else { ++$neg }
	}
	$i = $j + 1;
    }
    return 'nan' unless $pos && $neg;
    return ($rank_sum - $pos * ($pos + 1) / 2) / ($pos * $neg);
}

# ---------------------------------------------------------------------------
# Files

sub read_file {
    my ($file) = @_;
    open my $fh, '<', $file or die "Can't read $file: $!\n";
    local $/;
    return <$fh>;
}

sub write_file {
    my ($file, $text) = @_;
    open my $fh, '>', $file or die "Can't write $file: $!\n";
    print $fh $text;
    close $fh or die "Can't write $file: $!\n";
}

sub tail {
    my ($file, $n) = @_;
    my @lines = split /^/, (-e $file ? read_file ($file) : '');
    return join ('', @lines > $n ? @lines[-$n .. -1] : @lines);
}
