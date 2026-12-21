#!/usr/bin/env perl
# Parameter-recovery test for xrate.
#
# Usage: check-recovery.pl XRATE_COMMAND OUTPUT_DIR PREFIX
#
# PREFIX names a set of files in this directory (e.g. sim1.tree1):
#   PREFIX.eg       the grammar used to simulate the data (true parameters),
#                   including tolerances (initial-tol, mutate-tol, wait-tol,
#                   param-tol, max-errs)
#   PREFIX.seed.eg  the same grammar with the parameters reset to the seed values
#   PREFIX.stock    an alignment simulated from PREFIX.eg on the tree in PREFIX.nh,
#                   with the counts of the simulated substitution histories
#                   in "#=GF expected-chain-counts" lines
#
# The test runs xrate to
#  1. compute the expected counts under the true grammar (one round of EM),
#     and compares them with the simulated counts; and
#  2. train the seed grammar on the alignment, and compares the trained
#     parameters with the true ones.
# It passes if the fraction of comparisons outside tolerance is at most max-errs.
#
# The alignments were simulated by dart's 'simgram' program, which is no
# longer part of this repository.

use strict;
use warnings;
use File::Basename;
use File::Spec;

my $testdir;
BEGIN { $testdir = File::Basename::dirname (File::Spec->rel2abs ($0)) }
use lib File::Spec->catdir ($testdir, '..', '..', 'perl');

use PhyloGram;
use Stockholm;

die "Usage: $0 XRATE_COMMAND OUTPUT_DIR PREFIX\n" unless @ARGV == 3;
my ($xrate, $outdir, $prefix) = @ARGV;

my $perldir = File::Spec->catdir ($testdir, '..', '..', 'perl');
my $compare_params = "$^X -I$perldir $perldir/compareParams.pl";

my $true_grammar = "$testdir/$prefix.eg";
my $seed_grammar = "$testdir/$prefix.seed.eg";
my $alignment = "$testdir/$prefix.stock";
my $counts_grammar = "$outdir/$prefix.counts.eg";
my $trained_grammar = "$outdir/$prefix.trained.eg";

my %tolerance = ('initial-tol' => .1, 'mutate-tol' => .1, 'wait-tol' => .1,
		 'param-tol' => .1, 'max-errs' => .1);
my $gram = PhyloGram->from_file ($true_grammar);
for my $name (keys %tolerance) {
    $tolerance{$name} = $gram->grammar->find ($name)->value
	if $gram->grammar->find_all ($name) > 0;
}

my ($tests, $errors) = (0, 0);

# 1. Expected counts under the true grammar vs. the counts of the simulated histories
run ("$xrate $alignment -g $true_grammar -t $counts_grammar --maxrounds 1 --noannotate");
my $stock = Stockholm->from_file ($alignment);
my $true_counts = DartSexpr->from_string (@{$stock->gf_ ("expected-chain-counts")});
my $xrate_counts = PhyloGram->from_file ($counts_grammar)->grammar->expected_chain_counts;

for my $true_block (@$true_counts) {
    my $term = "@{$true_block->term->values}";
    my ($xrate_block) = grep ("@{$_->term->values}" eq $term, @{$xrate_counts}[1 .. @$xrate_counts - 1]);
    die "No counts for terminal ($term) in $counts_grammar\n" unless $xrate_block;

    my %xrate_initial = map ((join ("", @{$_->state->values}) => $_->count->value), $xrate_block->find_all ('initial'));
    my %xrate_wait = map ((join ("", @{$_->state->values}) => $_->time->value), $xrate_block->find_all ('wait'));
    my %xrate_mutate = map ((join ("", @{$_->from->values}, ':', @{$_->to->values}) => $_->count->value), $xrate_block->find_all ('mutate'));

    for my $x ($true_block->find_all ('initial')) {
	my $state = join ("", @{$x->state->values});
	compare ($x->count->value, $xrate_initial{$state}, $tolerance{'initial-tol'}, "initial count of state $state");
    }
    for my $x ($true_block->find_all ('wait')) {
	my $state = join ("", @{$x->state->values});
	compare ($x->time->value, $xrate_wait{$state}, $tolerance{'wait-tol'}, "wait time in state $state");
    }
    for my $x ($true_block->find_all ('mutate')) {
	my $key = join ("", @{$x->from->values}, ':', @{$x->to->values});
	compare ($x->count->value, $xrate_mutate{$key}, $tolerance{'mutate-tol'}, "count of mutations $key");
    }
}

# 2. Parameters trained from the seed vs. the true parameters
run ("$xrate $alignment -g $seed_grammar -t $trained_grammar --mininc .001 --noannotate");
my $comparison = DartSexpr->from_string (`$compare_params $true_grammar $trained_grammar`);
die "compareParams.pl failed\n" if $?;
for my $param (@$comparison) {
    my $name = $param->param->value;
    my ($true_value, $trained_value) = map ($_->def->value, @{$param}[1 .. @$param - 1]);
    compare ($true_value, $trained_value, $tolerance{'param-tol'}, "parameter $name");
}

die "No comparisons were made\n" unless $tests;
my $fraction = $errors / $tests;
printf "%s: %d of %d comparisons outside tolerance (at most %g%% allowed)\n",
    $prefix, $errors, $tests, 100 * $tolerance{'max-errs'};
exit ($fraction <= $tolerance{'max-errs'} ? 0 : 1);

sub run {
    my ($command) = @_;
    print "Running: $command\n";
    system ("$command >>$outdir/$prefix.log 2>&1") == 0
	or die "Command failed (see $outdir/$prefix.log): $command\n";
}

# Relative error for values of at least 1, absolute error below that.
sub compare {
    my ($expected, $actual, $tol, $what) = @_;
    ++$tests;
    if (!defined $actual) {
	print "  $what: missing from xrate's output\n";
	++$errors;
	return;
    }
    my $max = abs ($expected) > abs ($actual) ? abs ($expected) : abs ($actual);
    my $error = abs ($expected - $actual) / ($max < 1 ? 1 : $max);
    my $ok = $error <= $tol;
    printf "  %-40s expected %-10s got %-10s %s\n", $what, $expected, $actual,
	$ok ? "ok" : "OUTSIDE TOLERANCE ($tol)";
    ++$errors unless $ok;
}
