#!/usr/bin/env perl
# Runs xrate's tests. See tests/README.md.
#
# Usage: tests/run-tests.pl [options] [NAME...]
#
# Runs the tests whose names (SUITE/TEST) contain any of the NAMEs, or all
# tests. The suites are:
#   scheme       Scheme code in grammars (tests/scheme/*.eg)
#   regression   xrate commands, compared with stored outputs (tests/regression)
#   grammars     loading and expanding every grammar in grammars/, compared
#                with stored fingerprints (tests/grammars/expected.txt)
#   xrange       training on simulated data; parameters must be in stored
#                ranges (tests/xrange)
#   simulation   training on simulated data; parameters and expected counts
#                must match the simulation (tests/simulation)
#   analyses     the analysis grammars (grammars/analyses) on alignments
#                simulated with xrate --simulate: the truth must be recovered
#                (tests/tools/validate-analysis.pl --size small --check)
#
# Options:
#   --xrate CMD   how to run xrate (default: bin/xrate). For the WebAssembly
#                 build: --xrate "node bin/xrate.js"
#   --update      store the current outputs as the expected outputs of the
#                 regression and grammars suites (review them with git diff)
#   --jobs N      run N tests at a time (default: the number of CPUs)
#   --list        list the tests, without running them
#   --verbose     report every test, and more about failures
#
# Each test's outputs are left in tests/output/SUITE/TEST/. The exit status
# is 0 if every test passed.

use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/tools";
use Cwd qw(abs_path);
use File::Basename qw(basename dirname);
use File::Copy qw(copy);
use File::Find;
use File::Path qw(make_path remove_tree);
use Getopt::Long;
use POSIX qw(WIFSIGNALED WTERMSIG);
use OutputCompare qw(compare_files fingerprint_file compare_fingerprints);

$| = 1;  # report each test as it finishes
my $root = abs_path ("$FindBin::Bin/..");
chdir $root or die "Can't cd to $root: $!\n";

my $xrate = 'bin/xrate';
my ($update, $list, $verbose) = (0, 0, 0);
my $jobs = cpu_count();
GetOptions ('xrate=s' => \$xrate, 'update' => \$update, 'jobs=i' => \$jobs,
            'list' => \$list, 'verbose' => \$verbose)
    or die "Usage: $0 [--xrate CMD] [--update] [--jobs N] [--list] [--verbose] [NAME...]\n";
$jobs = 1 if $jobs < 1;

my $output_root = 'tests/output';
my $large_output = 100_000;  # bytes; larger expected outputs are stored as fingerprints
my $grammar_expected_file = 'tests/grammars/expected.txt';
my %grammar_expected;

my @tests = (scheme_tests(), regression_tests(), grammar_tests(), xrange_tests(), simulation_tests(), analysis_tests());
if (@ARGV) {
    my @patterns = @ARGV;
    @tests = grep { my $name = $_->{name}; grep { index ($name, $_) >= 0 } @patterns } @tests;
    die "No tests match: @ARGV\n" unless @tests;
}
if ($list) {
    print "$_->{name}\n" for @tests;
    exit 0;
}

unless (-x (split ' ', $xrate)[0] || $xrate =~ /\s/) {
    die "Can't find xrate at '$xrate': build it with make, or give its location with --xrate\n";
}

print "Running ", scalar (@tests), " tests with '$xrate'\n";
my %result = run_all (\@tests);

my @failed = grep { !$result{$_->{name}}{ok} } @tests;
if ($update) {
    update_expected (\@tests, \%result);
}
printf "\n%d of %d tests passed\n", @tests - @failed, scalar (@tests);
if (@failed) {
    print "Failed:\n", map ("  $_->{name}\n", @failed);
    print "(outputs are in $output_root/)\n";
}
exit (@failed ? 1 : 0);

# ---------------------------------------------------------------------------
# Running tests

sub run_all {
    my ($tests) = @_;
    my %result;
    my %running;  # pid => test
    my @queue = @$tests;
    while (@queue || %running) {
        while (@queue && keys (%running) < $jobs) {
            my $test = shift @queue;
            $test->{dir} = "$output_root/$test->{name}";
            remove_tree ($test->{dir});
            make_path ($test->{dir});
            my $pid = fork;
            die "fork: $!\n" unless defined $pid;
            if ($pid == 0) {
                my ($ok, $message) = eval { $test->{run}->($test) };
                ($ok, $message) = (0, "test script error: $@") if $@;
                open my $fh, '>', "$test->{dir}/result" or die;
                print $fh ($ok ? "PASS\n" : "FAIL\n"), $message // '';
                close $fh;
                exit 0;
            }
            $running{$pid} = $test;
        }
        my $pid = wait;
        last if $pid < 0;
        my $test = delete $running{$pid} or next;
        my ($ok, $message) = (0, "test did not report a result");
        if (open my $fh, '<', "$test->{dir}/result") {
            local $/;
            my $text = <$fh>;
            ($ok, $message) = ($text =~ /^PASS\n/ ? 1 : 0, $text =~ s/^\w+\n//r);
        }
        $result{$test->{name}} = { ok => $ok, message => $message };
        if ($ok) {
            print "ok   $test->{name}", ($verbose && $message ne '' ? " ($message)" : ''), "\n";
        } else {
            print "FAIL $test->{name}\n";
            print map ("     $_\n", split /\n/, $message) if $message ne '';
        }
    }
    return %result;
}

# Runs xrate with the given arguments (a shell-quoted string, in which $OUT
# stands for the test's output directory). Returns the exit status, or -1 if
# xrate was killed by a signal. stdout and stderr go to files in the output
# directory.
sub run_xrate {
    my ($test, $args, %opt) = @_;
    $args =~ s/\$OUT\b/$test->{dir}/g;
    my $stdin = $opt{stdin} // '/dev/null';
    my $command = "$xrate $args < $stdin > $test->{dir}/stdout 2> $test->{dir}/stderr";
    write_file ("$test->{dir}/command", "$command\n");
    system ('/bin/sh', '-c', $command);
    return -1 if $? == -1 || WIFSIGNALED ($?);
    my $status = $? >> 8;
    # a shell reports a command killed by a signal as 128 + the signal number
    return $status > 128 ? -1 : $status;
}

sub status_message {
    my ($test, $status, $expected) = @_;
    my $what = $status < 0 ? "xrate crashed" : "xrate exited with status $status (expected $expected)";
    return "$what\n" . tail ("$test->{dir}/stderr", 10);
}

# ---------------------------------------------------------------------------
# Suite: scheme
#
# Each tests/scheme/*.eg file is a grammar whose Scheme code makes checks
# (see tests/scheme/check.scm). xrate must exit with status 0, having
# printed "# N checks, 0 failed". A line ";; xrate-args: ARGS" in the file
# replaces the default arguments (-noa -x $OUT/expanded.eg).

sub scheme_tests {
    my @tests;
    for my $file (sort glob ('tests/scheme/*.eg')) {
        next if basename ($file) eq 'minimal.eg';
        my $args = '-noa -x $OUT/expanded.eg';
        for (read_file_lines ($file)) {
            $args = $1 if /^;;\s*xrate-args:\s*(.*?)\s*$/;
        }
        push @tests, {
            name => 'scheme/' . basename ($file, '.eg'),
            run => sub {
                my ($test) = @_;
                my $status = run_xrate ($test, "-g $file $args");
                my $stdout = read_file ("$test->{dir}/stdout");
                my @not_ok = $stdout =~ /^(not ok .*)$/mg;
                return (0, join ("\n", @not_ok, status_message ($test, $status, 0))) if $status != 0;
                return (0, join ("\n", @not_ok)) if @not_ok;
                return (0, "no summary line ('# N checks, 0 failed') in the output")
                    unless $stdout =~ /^# (\d+) checks, 0 failed$/m;
                return (1, "$1 checks");
            },
        };
    }
    return @tests;
}

# ---------------------------------------------------------------------------
# Suite: regression
#
# tests/regression/cases has one line per test:
#   NAME | ARGUMENTS | EXIT STATUS | STDERR REGEX
# (the last two fields are optional; the default exit status is 0). $OUT in
# the arguments is the test's output directory. Every file in
# tests/regression/expected/NAME/ must match the file of the same name in
# the output directory (stdout is the standard output); FILE.fingerprint
# holds the fingerprint of a large FILE. stderr is not compared.

sub regression_tests {
    my @tests;
    for my $line (read_file_lines ('tests/regression/cases')) {
        next if $line =~ /^\s*(#|$)/;
        my ($name, $args, $exit, $stderr_re) = map { s/^\s+|\s+$//gr } split /\|/, $line, 4;
        die "Bad line in tests/regression/cases: $line\n" unless defined $args && $name =~ /^[\w.-]+$/;
        $exit = 0 unless defined $exit && $exit ne '';
        push @tests, {
            name => "regression/$name",
            expected => "tests/regression/expected/$name",
            run => sub {
                my ($test) = @_;
                my $status = run_xrate ($test, $args);
                return (0, status_message ($test, $status, $exit)) if $status != $exit;
                if (defined $stderr_re && $stderr_re ne '') {
                    my $stderr = read_file ("$test->{dir}/stderr");
                    return (0, "standard error does not match /$stderr_re/:\n" . tail ("$test->{dir}/stderr", 10))
                        unless $stderr =~ /$stderr_re/m;
                }
                return compare_outputs ($test) unless $update;
                return (1, '');
            },
            update => \&update_regression_outputs,
        };
    }
    return @tests;
}

sub output_files {
    my ($dir) = @_;
    opendir my $dh, $dir or return ();
    my @files = sort grep { -f "$dir/$_" && !/^(stderr|command|result)$/ && -s "$dir/$_" } readdir $dh;
    return @files;
}

sub compare_outputs {
    my ($test) = @_;
    my @problems;
    my %expected;
    if (opendir my $dh, $test->{expected}) {
        $expected{$_} = 1 for grep { -f "$test->{expected}/$_" } readdir $dh;
    }
    for my $file (sort keys %expected) {
        if ($file =~ /^(.*)\.fingerprint$/) {
            my $output = "$test->{dir}/$1";
            if (!-e $output) { push @problems, "$1: missing"; next }
            my ($want) = read_file_lines ("$test->{expected}/$file");
            my @diff = compare_fingerprints ($want, fingerprint_file ($output));
            push @problems, map ("$1 (fingerprint): $_", @diff);
        } else {
            my $output = "$test->{dir}/$file";
            if (!-e $output) { push @problems, "$file: missing"; next }
            my @diff = compare_files ("$test->{expected}/$file", $output);
            push @problems, "$file differs from $test->{expected}/$file:", @diff if @diff;
        }
    }
    for my $file (output_files ($test->{dir})) {
        push @problems, "$file: not in $test->{expected}/ (store it with --update)"
            unless $expected{$file} || $expected{"$file.fingerprint"};
    }
    return @problems ? (0, join ("\n", @problems)) : (1, '');
}

sub update_regression_outputs {
    my ($test) = @_;
    remove_tree ($test->{expected});
    my @files = output_files ($test->{dir});
    return unless @files;
    make_path ($test->{expected});
    for my $file (@files) {
        if (-s "$test->{dir}/$file" > $large_output) {
            write_file ("$test->{expected}/$file.fingerprint", fingerprint_file ("$test->{dir}/$file") . "\n");
        } else {
            copy ("$test->{dir}/$file", "$test->{expected}/$file") or die "copy: $!\n";
        }
    }
}

# ---------------------------------------------------------------------------
# Suite: grammars
#
# Every grammar in grammars/ is loaded and macro-expanded (xrate -x), with no
# alignment and with tests/data/tree.stk. The exit status and the
# fingerprint of the expanded grammar must match tests/grammars/expected.txt.

# Returns a description of every probability group in an expanded grammar
# whose members do not sum to 1. xrate normalizes probability groups when it
# loads a grammar (PScores::normalise), so a group that is still off in the
# grammar xrate writes back out is a bug. Single-member groups are rate
# parameters, not probabilities, and are skipped.
sub unnormalised_pgroups {
    my ($file) = @_;
    my $text = join ('', read_file_lines ($file));
    $text =~ s/;[^\n]*//g;  # strip comments
    my @bad;
    while ($text =~ /\((?:const-)?pgroup\b/g) {
        my $start = $-[0];
        # find the end of this (const-)pgroup form
        my ($depth, $pos) = (0, $start);
        while ($pos < length $text) {
            my $c = substr ($text, $pos, 1);
            ++$depth if $c eq '(';
            if ($c eq ')') { last unless --$depth; }
            ++$pos;
        }
        my $form = substr ($text, $start, $pos - $start + 1);
        # each argument of the form is one group: a list of (name value) pairs
        while ($form =~ /\(((?:\s*\(\s*[^\s()]+\s+[-+0-9.eE]+\s*\)){2,})\s*\)/g) {
            my @v = $1 =~ /\(\s*[^\s()]+\s+([-+0-9.eE]+)\s*\)/g;
            my $sum = 0; $sum += $_ for @v;
            push @bad, sprintf ("%d members sum to %.10g", scalar @v, $sum)
                if abs ($sum - 1) > 1e-6;
        }
    }
    return @bad;
}

sub grammar_tests {
    for my $line (-e $grammar_expected_file ? read_file_lines ($grammar_expected_file) : ()) {
        next if $line =~ /^\s*(#|$)/;
        my ($name, $rest) = $line =~ /^(\S+)\s+(.*)$/ or next;
        $grammar_expected{$name} = $rest;
    }
    my @grammars;
    find ({ wanted => sub { push @grammars, $File::Find::name if /\.eg$/ && -f $_ }, no_chdir => 1 }, 'grammars');
    my @tests;
    for my $grammar (sort @grammars) {
        my $short = $grammar =~ s{^grammars/}{}r;
        for my $mode ('expand', 'expand-with-tree') {
            my $name = "grammars/$short:$mode";
            my $args = "-g $grammar -x \$OUT/expanded.eg -noa" . ($mode eq 'expand' ? '' : ' tests/data/tree.stk');
            push @tests, {
                name => $name,
                run => sub {
                    my ($test) = @_;
                    my $status = run_xrate ($test, $args);
                    return (0, status_message ($test, $status, 'an error message')) if $status < 0;
                    my $actual = "exit=$status";
                    if ($status == 0 && -e "$test->{dir}/expanded.eg") {
                        $actual .= ' ' . fingerprint_file ("$test->{dir}/expanded.eg");
                        my @bad = unnormalised_pgroups ("$test->{dir}/expanded.eg");
                        return (0, join ("\n", "probability groups are not normalized:", @bad)) if @bad;
                    }
                    write_file ("$test->{dir}/fingerprint", "$actual\n");
                    return (1, '') if $update;
                    my $expected = $grammar_expected{$name};
                    return (0, "no expected result in $grammar_expected_file (store it with --update)")
                        unless defined $expected;
                    my ($want_exit) = $expected =~ /^exit=(\d+)/;
                    return (0, "xrate exited with status $status (expected $want_exit)\n" . tail ("$test->{dir}/stderr", 5))
                        if $status != $want_exit;
                    return (1, '') if $status != 0;
                    my @diff = compare_fingerprints ($expected, $actual);
                    return @diff ? (0, join ("\n", "expanded grammar differs from the stored fingerprint:", @diff)) : (1, '');
                },
                update => sub {
                    my ($test) = @_;
                    my ($fingerprint) = read_file_lines ("$test->{dir}/fingerprint");
                    $grammar_expected{$name} = $fingerprint if defined $fingerprint;
                },
            };
        }
    }
    return @tests;
}

sub write_grammar_expected {
    my @lines = ("# Expected results of the 'grammars' suite of tests/run-tests.pl:\n",
                 "# TEST exit=STATUS [fingerprint of the expanded grammar]\n",
                 "# Update with: tests/run-tests.pl --update grammars\n");
    push @lines, map ("$_ $grammar_expected{$_}\n", sort keys %grammar_expected);
    make_path (dirname ($grammar_expected_file));
    write_file ($grammar_expected_file, join ('', @lines));
}

# ---------------------------------------------------------------------------
# Suite: xrange
#
# For each tests/xrange/NAME.stockholm with a NAME.xrange, xrate is trained
# on the alignment (with the options in its "#=GF CC xrate OPTIONS" line),
# and the trained rate matrix (as printed by perl/xgram2hsm.pl) must lie in
# the ranges given in NAME.xrange (MIN:MAX, or an exact value). A
# "#=GF CC fail" line marks a test that is expected to fail.

sub xrange_tests {
    my @tests;
    for my $stock (sort glob ('tests/xrange/*.stockholm')) {
        my $base = $stock =~ s/\.stockholm$//r;
        next unless -e "$base.xrange";
        my ($opts, $expect_fail) = ('', 0);
        for (read_file_lines ($stock)) {
            $opts = $1 if /^\s*#=GF\s+CC\s+xrate\s+(.*?)\s*$/;
            $expect_fail = 1 if /^\s*#=GF\s+CC\s+fail\s*$/;
        }
        # files named in the options are in tests/xrange
        $opts = join ' ', map { -e "tests/xrange/$_" ? "tests/xrange/$_" : $_ } split ' ', $opts;
        push @tests, {
            name => 'xrange/' . basename ($base),
            run => sub {
                my ($test) = @_;
                my $status = run_xrate ($test, "$opts $stock -t \$OUT/trained.xrate");
                return (0, status_message ($test, $status, 0)) if $status != 0;
                my @matrix = `perl -Iperl perl/xgram2hsm.pl $test->{dir}/trained.xrate 2>/dev/null`;
                return (0, "perl/xgram2hsm.pl failed") if $?;
                my @problems = check_ranges (\@matrix, [read_file_lines ("$base.xrange")]);
                return (1, 'failed, as expected') if @problems && $expect_fail;
                return (1, 'passed, although it is marked as expected to fail') if !@problems && $expect_fail;
                return @problems ? (0, join ("\n", @problems)) : (1, '');
            },
        };
    }
    return @tests;
}

sub check_ranges {
    my ($actual, $expected) = @_;
    my @problems;
    return ("xgram2hsm.pl printed " . @$actual . " lines; expected " . @$expected)
        if @$actual != @$expected;
    for my $i (0 .. $#$expected) {
        my @x = split ' ', $actual->[$i];
        my @d = split ' ', $expected->[$i];
        if (@x != @d) {
            push @problems, "line " . ($i + 1) . " has " . @x . " fields; expected " . @d;
            next;
        }
        for my $j (0 .. $#d) {
            if ($d[$j] =~ /^([-0-9.]+):([-0-9.]+)$/) {
                my ($min, $max) = $1 < $2 ? ($1, $2) : ($2, $1);
                push @problems, "line " . ($i + 1) . " field " . ($j + 1) . " is $x[$j]; expected $min to $max"
                    unless $x[$j] =~ /^[-+0-9.eE]+$/ && $x[$j] >= $min && $x[$j] <= $max;
            } elsif ($x[$j] ne $d[$j]) {
                push @problems, "line " . ($i + 1) . " field " . ($j + 1) . " is $x[$j]; expected $d[$j]";
            }
        }
    }
    return @problems;
}

# ---------------------------------------------------------------------------
# Suite: simulation (see tests/simulation/check-recovery.pl)

sub simulation_tests {
    my @tests;
    for my $grammar (sort glob ('tests/simulation/*.seed.eg')) {
        my $prefix = basename ($grammar, '.seed.eg');
        push @tests, {
            name => "simulation/$prefix",
            run => sub {
                my ($test) = @_;
                my $output = `perl tests/simulation/check-recovery.pl '$xrate' $test->{dir} $prefix 2>&1`;
                write_file ("$test->{dir}/check-recovery.log", $output);
                my ($summary) = $output =~ /^(.*outside tolerance.*)$/m;
                return ($? == 0, $summary // tail ("$test->{dir}/check-recovery.log", 10));
            },
        };
    }
    return @tests;
}

# ---------------------------------------------------------------------------
# Suite: analyses
#
# For each analysis grammar, tests/tools/validate-analysis.pl simulates a
# small alignment with known annotation, runs the analysis (training and
# annotation) and checks that the truth is recovered well enough. It prints
# "# N checks, M failed".

sub analysis_tests {
    my @tests;
    for my $analysis (qw(conservation-acceleration dnds-m0 dnds-classes lineage-acceleration)) {
        push @tests, {
            name => "analyses/$analysis",
            run => sub {
                my ($test) = @_;
                my $output = `perl tests/tools/validate-analysis.pl --xrate '$xrate' --out $test->{dir} --size small --check $analysis 2>&1`;
                write_file ("$test->{dir}/validate.log", $output);
                my ($summary) = $output =~ /^# (\d+ checks, \d+ failed)$/m;
                return ($? == 0, $? == 0 ? '' : ($summary ? "$summary\n" : '') . tail ("$test->{dir}/validate.log", 10));
            },
        };
    }
    return @tests;
}

# ---------------------------------------------------------------------------
# Updating expected outputs

sub update_expected {
    my ($tests, $result) = @_;
    my $grammars_updated = 0;
    for my $test (@$tests) {
        next unless $test->{update};
        # Only store the outputs of tests that ran as expected (correct exit
        # status, Scheme checks passing...): a failure must still be fixed.
        next unless $result->{$test->{name}}{ok};
        $test->{update}->($test);
        $grammars_updated = 1 if $test->{name} =~ m{^grammars/};
    }
    write_grammar_expected() if $grammars_updated;
    print "\nUpdated the expected outputs: review the changes with git diff\n";
}

# ---------------------------------------------------------------------------
# Utilities

sub read_file {
    my ($file) = @_;
    open my $fh, '<', $file or return '';
    local $/;
    return <$fh> // '';
}

sub read_file_lines {
    my ($file) = @_;
    open my $fh, '<', $file or return ();
    my @lines = <$fh>;
    chomp @lines;
    return @lines;
}

sub write_file {
    my ($file, $text) = @_;
    open my $fh, '>', $file or die "Can't write $file: $!\n";
    print $fh $text;
    close $fh;
}

sub tail {
    my ($file, $n) = @_;
    my @lines = read_file_lines ($file);
    @lines = @lines[-$n .. -1] if @lines > $n;
    return join '', map ("  | $_\n", @lines);
}

sub cpu_count {
    my $n = `getconf _NPROCESSORS_ONLN 2>/dev/null` || `sysctl -n hw.ncpu 2>/dev/null` || 1;
    chomp $n;
    return $n =~ /^\d+$/ && $n > 0 ? $n : 1;
}
