#!/usr/bin/env perl
# Works out, from a grammar alone, how much window overlap the JBrowse plugin
# needs for a given tolerance: it expands the grammar with xrate, classifies
# it (regular, so that windows are safe with enough overlap; or context-free,
# so that the overlap must also cover the band set by -l), and for a regular
# grammar computes the mixing rate of its column-to-column transition matrix.
# See doc/Windowing.md for what the numbers mean.
#
# Usage: window-overlap.pl [options] GRAMMAR...
#
# Options:
#   --epsilon E     tolerance for the posterior of a column (default 0.01)
#   --maxspan L     xrate's -l, for a context-free grammar (default: none)
#   --alignment F   an alignment, for grammars whose macros need one
#                   (lineage-acceleration.eg needs a tree)
#   --xrate CMD     how to run xrate (default: bin/xrate)
#   --expanded      the grammar files are already macro-expanded; don't run xrate
#
# Runs in the top-level directory of the repository.

use strict;
use warnings;
use FindBin;
use Cwd qw(abs_path);
use File::Temp qw(tempdir);
use Getopt::Long;
use List::Util qw(max min sum);

my $root = abs_path ("$FindBin::Bin/../..");
chdir $root or die "Can't cd to $root: $!\n";

my ($epsilon, $maxspan, $alignment, $xrate, $expanded) = (0.01, undef, undef, 'bin/xrate', 0);
GetOptions ('epsilon=f' => \$epsilon, 'maxspan=i' => \$maxspan, 'alignment=s' => \$alignment,
	    'xrate=s' => \$xrate, 'expanded' => \$expanded)
    or die "Usage: $0 [--epsilon E] [--maxspan L] [--alignment F] [--xrate CMD] [--expanded] GRAMMAR...\n";
@ARGV or die "Usage: $0 [options] GRAMMAR...\n";
my $tmp = tempdir ('window-overlap-XXXXXX', TMPDIR => 1, CLEANUP => 1);

for my $file (@ARGV) {
    print "=== $file\n";
    my $text = $expanded ? read_file ($file) : expand ($file);
    report (parse_grammar ($text));
    print "\n";
}
exit 0;

sub read_file { my ($f) = @_; open my $fh, '<', $f or die "Can't read $f: $!\n"; local $/; return <$fh> }

sub expand {
    my ($file) = @_;
    my $out = "$tmp/expanded.eg";
    my $cmd = "$xrate -g $file -x $out -noa " . ($alignment // "") . " </dev/null >/dev/null 2>$tmp/err";
    system ($cmd) == 0 or die "Failed: $cmd\n" . read_file ("$tmp/err");
    return read_file ($out);
}

# ---------------------------------------------------------------------------
# Reading the grammar

# A minimal S-expression reader: returns nested array references, atoms as
# strings. Comments and quoted strings are handled the way xrate does.
sub sexprs {
    my ($text) = @_;
    $text =~ s/"(?:[^"\\]|\\.)*"/"STRING"/g;
    my @token = $text =~ /(\(|\)|[^\s()";]+)/g;
    my (@stack, @top);
    for my $t (@token) {
	if ($t eq '(') { push @stack, [] }
	elsif ($t eq ')') {
	    my $done = pop @stack or die "Unbalanced ) in grammar\n";
	    @stack ? push (@{$stack[-1]}, $done) : push (@top, $done);
	}
	else { @stack ? push (@{$stack[-1]}, $t) : push (@top, $t) }
    }
    return @top;
}

sub find_all {
    my ($node, $key, $hits) = @_;
    $hits //= [];
    return $hits unless ref $node;
    push @$hits, $node if @$node && !ref $node->[0] && $node->[0] eq $key;
    find_all ($_, $key, $hits) for @$node;
    return $hits;
}

sub parse_grammar {
    my ($text) = @_;
    my ($grammar) = grep { ref $_ && @$_ && $_->[0] eq 'grammar' } sexprs ($text);
    die "No (grammar ...) form\n" unless $grammar;

    # parameter values: (pgroup ((name value) ...) ...) and (rate (name value) ...)
    my %param;
    for my $kind (qw(pgroup const-pgroup)) {
	for my $block (@{find_all ($grammar, $kind)}) {
	    for my $group (grep { ref } @$block) {
		for my $pair (grep { ref && @$_ == 2 && !ref $_->[0] } @$group) {
		    $param{$pair->[0]} = $pair->[1] if $pair->[1] =~ /^[\d.eE+-]+$/;
		}
	    }
	}
    }
    for my $kind (qw(rate const-rate)) {
	for my $block (@{find_all ($grammar, $kind)}) {
	    for my $pair (grep { ref && @$_ == 2 && !ref $_->[0] } @$block) {
		$param{$pair->[0]} = $pair->[1] if $pair->[1] =~ /^[\d.eE+-]+$/;
	    }
	}
    }

    # the terminals are the chains' pseudoterminals
    my %terminal;
    for my $kind (qw(chain hybrid-chain)) {
	for my $chain (@{find_all ($grammar, $kind)}) {
	    for my $t (grep { ref && @$_ && !ref $_->[0] && ($_->[0] eq 'terminal' || $_->[0] eq 'term') } @$chain) {
		# a terminal may appear reverse-complemented, as ~NAME
		for my $name (grep { ref } @$t) { $terminal{$_} = $terminal{"~$_"} = 1 for grep { !ref } @$name }
	    }
	}
    }

    # the production rules
    my @rule;
    for my $t (@{find_all ($grammar, 'transform')}) {
	my ($from) = map { $_->[1] } grep { ref && @$_ && $_->[0] eq 'from' } @$t;
	my ($to) = map { [@{$_}[1..$#$_]] } grep { ref && @$_ && $_->[0] eq 'to' } @$t;
	next unless defined $from;
	$to = [grep { !ref } @{$to->[0] // []}] if ref $to && @$to == 1 && ref $to->[0];
	my ($prob) = map { my $p = $_; join ' ', map { flatten ($_) } @{$p}[1..$#$p] }
	    grep { ref && @$_ && $_->[0] eq 'prob' } @$t;
	push @rule, { from => (ref $from ? $from->[0] : $from),
		      to => [ref $to ? @$to : ()],
		      prob => $prob };
    }
    return { param => \%param, terminal => \%terminal, rule => \@rule };
}

sub flatten { my ($n) = @_; return ref $n ? ('(', map (flatten ($_), @$n), ')') : $n }

# ---------------------------------------------------------------------------
# The expression language of (prob ...): numbers, parameter names, + * / ^ and
# parentheses, with juxtaposition meaning multiplication (grammar-format.md).

sub evaluate {
    my ($expr, $param) = @_;
    return 1 unless defined $expr && $expr =~ /\S/;
    my @token = $expr =~ /(\(|\)|\^|\*|\/|\+|[^\s()*\/+^]+)/g;
    my $pos = 0;
    my $value = parse_sum (\@token, \$pos, $param);
    return $value;
}

sub parse_sum {
    my ($t, $pos, $param) = @_;
    my $v = parse_product ($t, $pos, $param);
    while ($$pos < @$t && $t->[$$pos] eq '+') { ++$$pos; $v += parse_product ($t, $pos, $param) }
    return $v;
}

sub parse_product {
    my ($t, $pos, $param) = @_;
    my $v = parse_power ($t, $pos, $param);
    while ($$pos < @$t) {
	my $op = $t->[$$pos];
	if ($op eq '*') { ++$$pos; $v *= parse_power ($t, $pos, $param) }
	elsif ($op eq '/') { ++$$pos; my $d = parse_power ($t, $pos, $param); $v = $d ? $v / $d : 0 }
	elsif ($op eq ')' || $op eq '+') { last }
	else { $v *= parse_power ($t, $pos, $param) }   # juxtaposition
    }
    return $v;
}

sub parse_power {
    my ($t, $pos, $param) = @_;
    my $v = parse_atom ($t, $pos, $param);
    while ($$pos < @$t && $t->[$$pos] eq '^') { ++$$pos; $v = $v ** parse_atom ($t, $pos, $param) }
    return $v;
}

sub parse_atom {
    my ($t, $pos, $param) = @_;
    my $token = $t->[$$pos++] // die "Truncated expression\n";
    if ($token eq '(') {
	# (const P) evaluates to P
	++$$pos if ($t->[$$pos] // '') eq 'const';
	my $v = parse_sum ($t, $pos, $param);
	++$$pos if ($t->[$$pos] // '') eq ')';
	return $v;
    }
    return 0 + $token if $token =~ /^[\d.][\d.eE+-]*$/;
    die "No value for parameter '$token'\n" unless exists $param->{$token};
    return 0 + $param->{$token};
}

# ---------------------------------------------------------------------------
# Classifying the grammar and computing the mixing rate

sub report {
    my ($g) = @_;
    my ($terminal, $rule) = @$g{qw(terminal rule)};

    # emission shape: how many terminals a rule emits, and on which side of
    # the nonterminal it continues from
    my (%emits, %bifurc, $pairs, $columns);
    for my $r (@$rule) {
	my @t = grep { $terminal->{$_} } @{$r->{to}};
	my @n = grep { !$terminal->{$_} } @{$r->{to}};
	$bifurc{$r->{from}} = 1 if @n > 1;
	next unless @t;
	$emits{$r->{from}} = scalar @t;
	$columns = max ($columns // 0, scalar @t);
	# a pair emission has a terminal on each side of the nonterminal it
	# continues from
	my @to = @{$r->{to}};
	my ($first, $last) = ($to[0], $to[-1]);
	$pairs = 1 if @t >= 2 && $terminal->{$first} && $terminal->{$last};
    }
    my @emitting = sort keys %emits;
    my @bif = sort keys %bifurc;
    printf "states that emit: %d (%s)\n", scalar @emitting, join (' ', @emitting);
    printf "bifurcations from: %s\n", @bif ? join (' ', @bif) : 'none';
    printf "pair emissions: %s\n", $pairs ? 'yes' : 'no';

    if ($pairs || @bif) {
	print "context-free: a window's core is only safe if every structure it is\n",
	      "  responsible for fits inside the window, which needs the band (-l L)\n",
	      "  and overlap at least L; the posteriors also have a boundary effect\n",
	      "  beyond L (see doc/Windowing.md).\n";
	printf "  overlap >= %d columns (-l) plus the measured boundary allowance\n", $maxspan if defined $maxspan;
	return;
    }

    # a regular grammar: build the column-to-column transition matrix over
    # the emitting nonterminals, eliminating the non-emitting ones
    my %index = map { ($emitting[$_] => $_) } 0..$#emitting;
    my $K = @emitting;
    print "regular (single-column emissions): windows are safe with enough overlap\n" if $columns == 1;
    printf "each emitting state covers up to %d columns\n", $columns if $columns > 1;

    # weights of every rule, with "end" rules dropped and the rest normalized
    my (%weight, %from);
    for my $r (@$rule) {
	my $w = eval { evaluate ($r->{prob}, $g->{param}) };
	if ($@) { print "cannot evaluate '$r->{prob}': $@"; return }
	my @n = grep { !$terminal->{$_} } @{$r->{to}};
	next unless @n == 1;            # drop the transitions to end
	$weight{$r->{from}}{$n[0]} += $w;
	$from{$r->{from}} = 1;
	$from{$n[0]} //= 0;
    }
    my @state = sort keys %from;
    my %at = map { ($state[$_] => $_) } 0..$#state;

    # T[k][l] = probability that the column after one emitted by state k is
    # emitted by state l: follow the non-emitting states in between
    my @T;
    for my $k (0..$K-1) {
	my $after = $emitting[$k];
	# the nonterminal the emitting rule continues from, usually NAME*
	my ($rule_to) = grep { $_->{from} eq $after && grep { $terminal->{$_} } @{$_->{to}} } @$rule;
	my ($next) = grep { !$terminal->{$_} } @{$rule_to->{to}};
	my $row = reach ($next // $after, \%weight, \%index, \%at, \@emitting);
	my $total = sum (0, @$row) or do { print "state $emitting[$k] goes nowhere; not a Markov chain over columns\n"; return };
	$T[$k] = [map { $_ / $total } @$row];
    }

    my $lambda2 = second_eigenvalue (\@T);
    my $tau = birkhoff (\@T);
    my $per_column = $columns > 1 ? $lambda2 ** (1 / $columns) : $lambda2;
    printf "second eigenvalue of the transition matrix: %.6f%s\n", $lambda2,
	$columns > 1 ? sprintf (' (%.6f per column)', $per_column) : '';
    printf "Birkhoff contraction coefficient: %.6f\n", $tau;
    my $d = $per_column <= 0 ? 0 : $per_column < 1 ? log (1 / $epsilon) / log (1 / $per_column) : undef;
    my $dw = $tau <= 0 ? 0 : $tau < 1 ? log (1 / $epsilon) / log (1 / $tau) : undef;
    printf "for a tolerance of %g on a column's posterior:\n", $epsilon;
    printf "  context needed each side: %s columns (mixing rate), %s columns (worst case)\n",
	defined $d ? sprintf ('%.0f', $d) : 'unbounded', defined $dw ? sprintf ('%.0f', $dw) : 'unbounded';
    printf "  plugin overlap (twice that, since a core column has overlap/2 of context):\n";
    printf "    %s columns (mixing rate), %s columns (worst case)\n",
	defined $d ? sprintf ('%.0f', 2 * $d) : 'unbounded', defined $dw ? sprintf ('%.0f', 2 * $dw) : 'unbounded';
}

# All the emitting states reachable from $start through non-emitting ones,
# with the total weight of the paths. Non-emitting states are eliminated by
# iterating to convergence, which is enough for the grammars here (their
# non-emitting states form a directed acyclic graph).
sub reach {
    my ($start, $weight, $index, $at, $emitting) = @_;
    my @row = (0) x scalar @$emitting;
    my %mass = ($start => 1);
    for (1 .. 100) {
	my %next;
	my $moved = 0;
	for my $s (keys %mass) {
	    next unless $mass{$s} > 0;
	    if (exists $index->{$s}) { $row[$index->{$s}] += $mass{$s}; next }
	    for my $d (keys %{$weight->{$s} // {}}) { $next{$d} += $mass{$s} * $weight->{$s}{$d}; $moved = 1 }
	}
	last unless $moved;
	%mass = %next;
    }
    return \@row;
}

# |lambda_2| of a row-stochastic matrix, by power iteration on a row vector
# whose entries add up to zero. That subspace is invariant (u T . 1 = u . 1)
# and complementary to the stationary distribution, which is why it is the
# one the error in a forward message lives in: the error is a signed measure
# of total mass zero. The entries are re-centred at every step, because
# rounding would otherwise let the stationary component back in, and the
# growth factor is averaged in the log, so that a complex pair of second
# eigenvalues (whose iterates oscillate) gives the right modulus.
sub second_eigenvalue {
    my ($T) = @_;
    my $K = scalar @$T;
    return 0 if $K < 2;
    my $best = 0;
    for my $trial (0, 1) {
	my @u = map { $trial ? sin (1.7 * $_ + 0.3) : ($_ % 2 ? 1 : -1) } 0..$K-1;
	recentre (\@u);
	my ($steps, $logsum) = (0, 0);
	for my $step (1..2000) {
	    my @v = (0) x $K;
	    for my $k (0..$K-1) { next unless $u[$k]; $v[$_] += $u[$k] * $T->[$k][$_] for 0..$K-1 }
	    recentre (\@v);
	    my $norm = sum (map { abs $_ } @v);
	    last if $norm < 1e-200;
	    # the first steps are transient: only average once settled
	    if ($step > 50) { $logsum += log ($norm / sum (map { abs $_ } @u)); ++$steps }
	    @u = map { $_ / $norm } @v;
	}
	$best = max ($best, $steps ? exp ($logsum / $steps) : 0);
    }
    return $best;
}

# tau(T) = (1 - sqrt(phi)) / (1 + sqrt(phi)) with phi the smallest of the
# ratios (T_kl T_k'l') / (T_k'l T_kl'): the factor by which T contracts the
# Hilbert projective metric, whatever the data (Birkhoff's theorem). It is 1,
# meaning no guaranteed contraction, if T has a zero entry.
sub recentre {
    my ($u) = @_;
    my $mean = sum (@$u) / @$u;
    $_ -= $mean for @$u;
}

sub birkhoff {
    my ($T) = @_;
    my $K = scalar @$T;
    my $phi = 1;
    for my $k (0..$K-1) {
	for my $l (0..$K-1) {
	    for my $k2 (0..$K-1) {
		for my $l2 (0..$K-1) {
		    my $den = $T->[$k2][$l] * $T->[$k][$l2];
		    next unless $den > 0;
		    my $r = $T->[$k][$l] * $T->[$k2][$l2] / $den;
		    $phi = $r if $r < $phi;
		}
	    }
	}
    }
    return 1 if $phi <= 0;
    my $s = sqrt ($phi);
    return (1 - $s) / (1 + $s);
}
