#!/usr/bin/env perl

# Checks ChainDat's expression evaluator against the rules xrate itself uses in
# PFunc_builder::init_pfunc (src/seq/psexpr.cc). Needs only Perl: no MetaPost,
# no LaTeX, no xrate. Run it directly, or through "make test".

use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/../../perl";
use ChainDat;

my ($checks, $failed) = (0, 0);

sub close_enough {
    my ($name, $got, $want) = @_;
    ++$checks;
    my $ok = defined ($got) && abs ($got - $want) < 1e-9;
    print $ok ? "ok   $name\n" : "FAIL $name (got " . (defined $got ? $got : 'undef') . ", wanted $want)\n";
    ++$failed unless $ok;
}

sub dies {
    my ($name, $expr) = @_;
    ++$checks;
    my $value = eval { chain()->parseParams ($expr) };
    my $ok = !defined ($value);
    print $ok ? "ok   $name\n" : "FAIL $name (returned $value, expected an error)\n";
    ++$failed unless $ok;
}

# A ChainDat holding just the parameters the expressions below refer to. It is
# built directly rather than through new(), which wants a chain S-expression to
# count states from; parseParams needs only the parameters. ChainDat lowercases
# parameter names, so these are given in lower case.
sub chain {
    return bless { params => { mu => 2, nu => 4, pi_c => 0.25, zero => 0 },
		   chain => [], N => '' }, 'ChainDat';
}

sub value {
    my ($expr) = @_;
    return chain()->parseParams ($expr);
}

# An expression arrives as a nested array: atoms are strings, parenthesized
# subexpressions are array references.
close_enough ('a bare number', value (['1.5']), 1.5);
close_enough ('a bare parameter', value (['mu']), 2);
close_enough ('a parameter whose value is zero', value (['zero']), 0);
close_enough ('scientific notation', value (['1.5e-3']), 0.0015);
close_enough ('an expression wrapped in parentheses', value ([['mu']]), 2);

close_enough ('terms side by side are multiplied', value (['mu', 'pi_c']), 0.5);
close_enough ('an explicit * multiplies too', value (['mu', '*', 'pi_c']), 0.5);
close_enough ('+ sums', value (['mu', '+', 'nu']), 6);
close_enough ('/ divides by the next factor only', value (['nu', '/', 'mu', 'mu']), 4);
close_enough ('a sum of products', value (['mu', 'pi_c', '+', 'nu', 'pi_c']), 1.5);

# (const X) is the value of X. xrate holds such a parameter fixed while
# training; here it is simply a value. An earlier evaluator joined the atoms
# into a string and passed them to eval, so it could not read this at all.
close_enough ('(const x) is the value of x', value ([['const', 'nu']]), 4);
close_enough ('(const x) multiplies into a product', value ([['const', 'nu'], 'pi_c']), 1);
close_enough ('(const x) in a sum', value ([['const', 'mu'], '+', ['const', 'nu']]), 6);

close_enough ('(x ^ n) raises x to the power n', value ([['mu'], '^', '3']), 8);
close_enough ('a power multiplies into a product', value ([[['mu'], '^', '2'], 'pi_c']), 1);

close_enough ('a nested sum times a parameter',
	      value ([['pi_c', '+', 'pi_c'], '*', ['const', 'nu']]), 2);

dies ('an undefined parameter is an error', ['nosuchparam']);
dies ('a non-numeric exponent is an error', [['mu'], '^', 'nu']);
dies ('an isolated const is an error', [['const']]);

print "# $checks checks, $failed failed\n";
exit ($failed ? 1 : 0);
