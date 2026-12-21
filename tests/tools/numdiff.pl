#!/usr/bin/env perl
# Compare two text files, allowing numbers to differ slightly.
#
# Usage: numdiff.pl [--rel R] [--abs A] [--ignore REGEX]... EXPECTED ACTUAL
#
# Lines are split into numbers and the text between them. The text must match
# exactly; two numbers match if |x - y| <= A + R * max(|x|, |y|) (defaults:
# R = 1e-4, A = 1e-9), or if they are the same infinity or both NaN. Lines
# matching an --ignore pattern (in either file) are skipped.
#
# This makes the comparison independent of the rounding differences that
# arise between compilers, libm implementations and WebAssembly.
# Exits 0 if the files match, 1 if they differ (describing the first few
# differences on stdout), 2 on error.

use strict;
use warnings;
use Getopt::Long;

my ($rel, $abs) = (1e-4, 1e-9);
my @ignore;
GetOptions ('rel=f' => \$rel, 'abs=f' => \$abs, 'ignore=s' => \@ignore)
    or die "Usage: $0 [--rel R] [--abs A] [--ignore REGEX]... EXPECTED ACTUAL\n";
@ARGV == 2 or die "Usage: $0 [--rel R] [--abs A] [--ignore REGEX]... EXPECTED ACTUAL\n";
my ($expected_file, $actual_file) = @ARGV;

my $number = qr/[-+]?(?:inf(?:inity)?|nan|(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)/i;

sub read_lines {
    my ($file) = @_;
    open my $fh, '<', $file or do { print STDERR "Can't read $file: $!\n"; exit 2 };
    my @lines;
    while (my $line = <$fh>) {
        chomp $line;
        next if grep { $line =~ /$_/ } @ignore;
        push @lines, $line;
    }
    return \@lines;
}

# Split a line into (text, number, text, number, ..., text).
# A number must not be preceded by a word character (so that the "1" in
# "node_1" or "x1" is text) unless the preceding text ends in "e"/"E" being
# part of an exponent, which the regex already absorbs.
sub tokens {
    my ($line) = @_;
    my @parts;
    my $text = '';
    while ($line =~ /\G(.*?)(?<![\w.])($number)(?![\w.])/gc) {
        push @parts, $text . $1, $2;
        $text = '';
    }
    $text .= substr ($line, pos ($line) // 0);
    push @parts, $text;
    return @parts;
}

sub numbers_match {
    my ($x, $y) = @_;
    my ($lx, $ly) = (lc $x, lc $y);
    for ($lx, $ly) { s/^\+//; s/infinity/inf/; }
    return 1 if $lx eq $ly;
    my $x_special = $lx =~ /inf|nan/;
    my $y_special = $ly =~ /inf|nan/;
    return 0 if $x_special || $y_special;
    my $diff = abs ($x - $y);
    my $scale = abs ($x) > abs ($y) ? abs ($x) : abs ($y);
    return $diff <= $abs + $rel * $scale;
}

my $expected = read_lines ($expected_file);
my $actual = read_lines ($actual_file);

my $differences = 0;
my $max_reported = 5;
my $n = @$expected > @$actual ? @$expected : @$actual;
for (my $i = 0; $i < $n; ++$i) {
    my $e = $expected->[$i];
    my $a = $actual->[$i];
    my $same;
    if (!defined $e || !defined $a) {
        $same = 0;
    } elsif ($e eq $a) {
        $same = 1;
    } else {
        my @et = tokens ($e);
        my @at = tokens ($a);
        $same = @et == @at;
        for (my $k = 0; $same && $k < @et; ++$k) {
            $same = ($k % 2) ? numbers_match ($et[$k], $at[$k]) : ($et[$k] eq $at[$k]);
        }
    }
    next if $same;
    ++$differences;
    if ($differences <= $max_reported) {
        printf "line %d:\n  expected: %s\n  actual:   %s\n", $i + 1,
            defined $e ? $e : '(end of file)', defined $a ? $a : '(end of file)';
    }
}
if ($differences > $max_reported) {
    printf "... and %d more differing lines\n", $differences - $max_reported;
}
exit ($differences ? 1 : 0);
