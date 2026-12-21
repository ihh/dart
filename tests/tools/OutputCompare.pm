package OutputCompare;

# Comparison of xrate's text outputs, allowing numbers to differ slightly.
#
# Lines are split into numbers and the text between them. The text must match
# exactly; two numbers match if |x - y| <= abs + rel * max(|x|, |y|), or if
# they are the same infinity or both NaN. This makes comparisons independent
# of the rounding differences between compilers, libm implementations and
# WebAssembly.
#
# For large outputs, a "fingerprint" can be stored instead of the whole
# output: the md5 of the text with every number replaced by '#', the count of
# numbers, and checksums of the numbers' values. Fingerprints match if the
# text is identical and the checksums agree to within a relative tolerance.

use strict;
use warnings;
use Digest::MD5 qw(md5_hex);
use Exporter 'import';

our @EXPORT_OK = qw(compare_files fingerprint_file compare_fingerprints read_lines);

# Text that varies from run to run is replaced before comparison.
our @MASKS = ([qr/\(unix-time [0-9]+\)/, '(unix-time *)']);

my $number = qr/[-+]?(?:inf(?:inity)?|nan|(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)/i;

sub read_lines {
    my ($file, $ignore) = @_;
    open my $fh, '<', $file or die "Can't read $file: $!\n";
    my @lines;
    while (my $line = <$fh>) {
        chomp $line;
        $line =~ s/\r$//;
        next if $ignore && grep { $line =~ /$_/ } @$ignore;
        for my $mask (@MASKS) {
            $line =~ s/$mask->[0]/$mask->[1]/g;
        }
        push @lines, $line;
    }
    return \@lines;
}

# Split a line into (text, number, text, number, ..., text).
# A number must not be next to a word character or '.' (so that the "1" in
# "node_1" or "x1" is text).
sub tokens {
    my ($line) = @_;
    my @parts;
    while ($line =~ /\G(.*?)(?<![\w.])($number)(?![\w.])/gc) {
        push @parts, $1, $2;
    }
    push @parts, substr ($line, pos ($line) // 0);
    return @parts;
}

sub is_special {
    my ($x) = @_;
    return $x =~ /inf|nan/i;
}

sub normalize_special {
    my ($x) = @_;
    $x = lc $x;
    $x =~ s/^\+//;
    $x =~ s/infinity/inf/;
    $x =~ s/^-nan/nan/;
    return $x;
}

sub numbers_match {
    my ($x, $y, $rel, $abs) = @_;
    return 1 if $x eq $y;
    if (is_special ($x) || is_special ($y)) {
        return is_special ($x) && is_special ($y) && normalize_special ($x) eq normalize_special ($y);
    }
    my $scale = abs ($x) > abs ($y) ? abs ($x) : abs ($y);
    return abs ($x - $y) <= $abs + $rel * $scale;
}

# compare_files (EXPECTED_FILE, ACTUAL_FILE, rel => R, abs => A, ignore => [REGEX...], max_reported => N)
# Returns a list of descriptions of the differing lines (empty if the files match).
sub compare_files {
    my ($expected_file, $actual_file, %opt) = @_;
    my $rel = $opt{rel} // 1e-4;
    my $abs = $opt{abs} // 1e-9;
    my $max_reported = $opt{max_reported} // 5;
    my $expected = read_lines ($expected_file, $opt{ignore});
    my $actual = read_lines ($actual_file, $opt{ignore});

    my @report;
    my $differences = 0;
    my $n = @$expected > @$actual ? @$expected : @$actual;
    for (my $i = 0; $i < $n; ++$i) {
        my ($e, $a) = ($expected->[$i], $actual->[$i]);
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
                $same = ($k % 2) ? numbers_match ($et[$k], $at[$k], $rel, $abs) : ($et[$k] eq $at[$k]);
            }
        }
        next if $same;
        ++$differences;
        if ($differences <= $max_reported) {
            push @report, sprintf ("line %d:\n  expected: %s\n  actual:   %s", $i + 1,
                                   defined $e ? $e : '(end of file)', defined $a ? $a : '(end of file)');
        }
    }
    push @report, sprintf ("... and %d more differing lines", $differences - $max_reported)
        if $differences > $max_reported;
    return @report;
}

# fingerprint_file (FILE) returns a one-line fingerprint:
#   lines=N text=MD5 numbers=K sum=S abs=A weighted=W
# where S, A and W are the sum of the (finite) numbers, of their absolute
# values, and of the numbers weighted by their position (so that numbers
# that swap places are noticed). Infinities and NaNs count as text.
sub fingerprint_file {
    my ($file) = @_;
    my $lines = read_lines ($file);
    my $md5 = Digest::MD5->new;
    my ($count, $sum, $sum_abs, $weighted) = (0, 0, 0, 0);
    for my $line (@$lines) {
        my @t = tokens ($line);
        for (my $k = 0; $k < @t; ++$k) {
            if ($k % 2 && !is_special ($t[$k])) {
                my $x = $t[$k];
                $md5->add ('#');
                $sum += $x;
                $sum_abs += abs ($x);
                $weighted += $x * (1 + ($count % 17) / 17);
                ++$count;
            } else {
                $md5->add ($k % 2 ? normalize_special ($t[$k]) : $t[$k]);
            }
        }
        $md5->add ("\n");
    }
    return sprintf ("lines=%d text=%s numbers=%d sum=%.10g abs=%.10g weighted=%.10g",
                    scalar (@$lines), $md5->hexdigest, $count, $sum, $sum_abs, $weighted);
}

# compare_fingerprints (EXPECTED, ACTUAL, rel => R)
# Returns a list of differences (empty if the fingerprints match). The
# checksums must agree to within R (default 1e-5) times the sum of the
# absolute values of the numbers.
sub compare_fingerprints {
    my ($expected, $actual, %opt) = @_;
    my $rel = $opt{rel} // 1e-5;
    my %e = $expected =~ /(\w+)=(\S+)/g;
    my %a = $actual =~ /(\w+)=(\S+)/g;
    my @report;
    for my $key (qw(lines text numbers)) {
        push @report, "$key: expected $e{$key}, got " . ($a{$key} // '(none)')
            unless defined $a{$key} && defined $e{$key} && $a{$key} eq $e{$key};
    }
    return @report if @report;
    my $tolerance = 1e-9 + $rel * $e{abs};
    for my $key (qw(sum abs weighted)) {
        push @report, "$key of numbers: expected $e{$key}, got $a{$key}"
            unless abs ($e{$key} - $a{$key}) <= $tolerance;
    }
    return @report;
}

1;
