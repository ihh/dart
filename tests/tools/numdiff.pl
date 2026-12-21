#!/usr/bin/env perl
# Compare two text files, allowing numbers to differ slightly.
#
# Usage: numdiff.pl [--rel R] [--abs A] [--ignore REGEX]... EXPECTED ACTUAL
#        numdiff.pl --fingerprint FILE
#
# Lines are split into numbers and the text between them. The text must match
# exactly; two numbers match if |x - y| <= A + R * max(|x|, |y|) (defaults:
# R = 1e-4, A = 1e-9), or if they are the same infinity or both NaN. Lines
# matching an --ignore pattern (in either file) are skipped, and
# "(unix-time N)" is ignored. See OutputCompare.pm.
#
# Exits 0 if the files match, 1 if they differ (describing the first few
# differences on stdout), 2 on error. With --fingerprint, prints the
# fingerprint of FILE (as stored for large outputs by tests/run-tests.pl).

use strict;
use warnings;
use FindBin;
use lib $FindBin::Bin;
use Getopt::Long;
use OutputCompare qw(compare_files fingerprint_file);

my $usage = "Usage: $0 [--rel R] [--abs A] [--ignore REGEX]... EXPECTED ACTUAL\n"
          . "       $0 --fingerprint FILE\n";
my ($rel, $abs, $fingerprint) = (1e-4, 1e-9, 0);
my @ignore;
GetOptions ('rel=f' => \$rel, 'abs=f' => \$abs, 'ignore=s' => \@ignore, 'fingerprint' => \$fingerprint)
    or do { print STDERR $usage; exit 2 };

my @differences = eval {
    if ($fingerprint) {
        @ARGV == 1 or die $usage;
        print fingerprint_file ($ARGV[0]), "\n";
        ();
    } else {
        @ARGV == 2 or die $usage;
        compare_files (@ARGV, rel => $rel, abs => $abs, ignore => [map { qr/$_/ } @ignore]);
    }
};
if ($@) {
    print STDERR $@;
    exit 2;
}
print "$_\n" for @differences;
exit (@differences ? 1 : 0);
