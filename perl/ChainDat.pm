#!/usr/bin/perl -w

package ChainDat;

use strict;
use vars '@ISA';

use Carp;

use PhyloGram;

########## Handy variables ##########
my %nuc = (
	   A => 1,
	   C => 2,
	   G => 3,
	   T => 4,
	  );
my %dinuc = (
	     AA => 1,
	     AC => 2,
	     AG => 3,
	     AT => 4,
	     CA => 5,
	     CC => 6,
	     CG => 7,
	     CT => 8,
	     GA => 9,
	     GC => 10,
	     GG => 11,
	     GT => 12,
	     TA => 13,
	     TC => 14,
	     TG => 15,
	     TT => 16,
	    );
my %codon = (  # don't handle stop codons
	     AAA => 1,
	     AAC => 2,
	     AAG => 3,
	     AAT => 4,
	     ACA => 5,
	     ACC => 6,
	     ACG => 7,
	     ACT => 8,
	     AGA => 9,
	     AGC => 10,
	     AGG => 11,
	     AGT => 12,
	     ATA => 13,
	     ATC => 14,
	     ATG => 15,
	     ATT => 16,
	     CAA => 17,
	     CAC => 18,
	     CAG => 19,
	     CAT => 20,
	     CCA => 21,
	     CCC => 22,
	     CCG => 23,
	     CCT => 24,
	     CGA => 25,
	     CGC => 26,
	     CGG => 27,
	     CGT => 28,
	     CTA => 29,
	     CTC => 30,
	     CTG => 31,
	     CTT => 32,
	     GAA => 33,
	     GAC => 34,
	     GAG => 35,
	     GAT => 36,
	     GCA => 37,
	     GCC => 38,
	     GCG => 39,
	     GCT => 40,
	     GGA => 41,
	     GGC => 42,
	     GGG => 43,
	     GGT => 44,
	     GTA => 45,
	     GTC => 46,
	     GTG => 47,
	     GTT => 48,
	     TAC => 49,
	     TAT => 50,
	     TCA => 51,
	     TCC => 52,
	     TCG => 53,
	     TCT => 54,
	     TGC => 55,
	     TGG => 56,
	     TGT => 57,
	     TTA => 58,
	     TTC => 59,
	     TTG => 60,
	     TTT => 61,
	    );
my %aa = (
	  A => 1,
	  C => 2,
	  D => 3,
	  E => 4,
	  F => 5,
	  G => 6,
	  H => 7,
	  I => 8,
	  K => 9,
	  L => 10,
	  M => 11,
	  N => 12,
	  P => 13,
	  Q => 14,
	  R => 15,
	  S => 16,
	  T => 17,
	  V => 18,
	  W => 19,
	  Y => 20,
	  );


# constructor
sub new {
    my ($class, $params, $chain) = @_;
    my $self = {
		'params' => {}, # parameter hashref
		'chain' => [],
		'N' => "",
	       };
    bless $self, $class;
    $self->params($params);
    $self->chain($chain);
    return $self->_initialize;
}

sub _initialize {
  my ($self) = @_;

  my @states = map(join("", @{$_->state->value}), $self->chain->find_all("initial"));
  $self->N(scalar(@states)); # compute alphabet size

  return $self;
}

# catch methods
sub AUTOLOAD {
  my ($self, @args) = @_;
  my $sub = our $AUTOLOAD; # $AUTOLOAD contains the fully qualified name of the original subroutine
  $sub =~ s/.*:://;

  # check for DESTROY
  return if $sub eq 'DESTROY';

  # check for params accessor, e.g. $self->params_Ka or $self->params_('Ka')
  if ($sub =~ /^params_(\S*)$/i) {
    my $param = lc($1);
    $param = shift @args unless (length $param); # this catches the argument 'Ka' in the second example usage given above
    if (!defined $self->{"params"}->{$param}) {
      $self->{"params"}->{$param} = ""; # if no such parameter exists, create one with the value ""
    }
    return $self->{"params"}->{$param};
  }

  # check for ordinary accessors
  # This has the effect of automatically implementing getter and setter methods.
  # If there's an instance variable $name, then the getter method is $self->name
  # and the setter method is $self->name('newName')
  if (exists $self->{$sub}) {
    if (@args > 1) { croak "Usage: $sub() or $sub(newValue)"; }
    return
      @args                      # if @args > 0
      ? $self->{$sub} = $args[0] # { $self->{$sub} = $args[0]; return $args[0]; }
      : $self->{$sub};           # else { return $self->{$sub}; }
  }

  croak "Unsupported method: $sub\n";
}


sub initToDat {
  my ($self, $dat) = @_;
  my $N = $self->N;

  my @states = map(join("", @{$_->state->value}), $self->chain->find_all("initial"));
  my $stopCodonFlag = 0;
  foreach my $i (@states) {
    my $newi = uc($i); # for simplicity, use uppercase DNA alphabet
    $newi =~ s/U/T/ig;
    if    ($N == 4) { print $dat "$nuc{$newi} "; }
    elsif ($N == 16) { print $dat "$dinuc{$newi} "; } # don't handle stop codons
    elsif (($N == 61) || ($N == 64)) { if (($newi eq "TAA") || ($newi eq "TAG") || ($newi eq "TGA")) { $stopCodonFlag = 1; next; }
		       print $dat "$codon{$newi} "; }
    elsif ($N == 20) { print $dat "$aa{$newi} "; }
    if ($self->chain->initial($i)) {
      my @values = $self->chain->initial($i)->prob->values;
      my $value = $self->parseParams(\@values);
      print $dat "$value\n";
    } else { print $dat "0\n"; } # init. prob. not specified
  }
  if ($stopCodonFlag) { print "\n\nWARNING: I'm ignoring the stop codons in your grammar!\n\n\n"; }
}


sub ratesToDat {
  my ($self, $dat) = @_;
  my $N = $self->N;

  # for fast indexing, it's necessary to make a lookup table of the rate matrix. The PhyloGram::Chain method "mutate_hash" does this
  my $mutateHash = $self->chain->mutate_hash;
  # get a list of states by extracting the "state" field of all child nodes named "initial" ("find_all" and "value" are DartSexpr methods)
  my @states = map(join("", @{$_->state->value}), $self->chain->find_all("initial"));
  foreach my $i (@states) {
    my $newi = uc($i);
    $newi =~ s/U/T/ig;
    foreach my $j (@states) {
      unless ($i eq $j) {
	my $newj = uc($j); # for simplicity, use uppercase DNA alphabet
	$newj =~ s/U/T/ig;
	if    ($N == 4)                  { print $dat "$nuc{$newi} $nuc{$newj} "; }
	elsif ($N == 16)                 { print $dat "$dinuc{$newi} $dinuc{$newj} "; } # don't handle stop codons
	elsif (($N == 61) || ($N == 64)) { if (($newi eq "TAA") || ($newi eq "TAG") || ($newi eq "TGA")) { next; }
					   if (($newj eq "TAA") || ($newj eq "TAG") || ($newj eq "TGA")) { next; }
					   print $dat "$codon{$newi} $codon{$newj} "; }
	elsif ($N == 20)                 { print $dat "$aa{$newi} $aa{$newj} "; }
	if ($self->chain->mutate($i, $j, $mutateHash)) { # if the mutation rate is specified in the grammar
	  my @values = $self->chain->mutate($i, $j, $mutateHash)->rate->values;
	  my $value = $self->parseParams(\@values);
	  print $dat "$value\n";
	} else { print $dat "0\n"; } # rate not specified
      }
    }
  }

}


# Evaluates a rate or probability expression the way xrate itself does, in
# PFunc_builder::init_pfunc (src/seq/psexpr.cc): juxtaposition and '*' both
# multiply, '+' sums, '/' divides by the next factor only, '(const X)' is the
# value of X (xrate holds such a parameter constant while training; here it is
# simply a value), and '(X ^ y)' raises X to the numeric power y.
#
# The expression is a nested list, so this walks it. An earlier version joined
# the atoms into a string and passed that to eval, which could not read
# '(const ...)' at all -- it died on every grammar that uses one, hky85.eg
# among them -- and silently mis-multiplied juxtaposed factors, since joining
# "0.25" and "0.5" gives "0.250.5".
sub parseParams {
  my ($self, $values) = @_;
  return $self->parseAtom ($values) unless ref $values;

  # (F ^ C): a power, not a product
  if (@$values == 3 && !ref ($values->[1]) && $values->[1] eq "^" && !ref ($values->[2])) {
    my $exponent = $values->[2];
    croak "\n\nThe exponent '$exponent' is not a number\n\n\n"
      unless $exponent =~ /^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/;
    return $self->parseParams ($values->[0]) ** $exponent;
  }

  # f is the sum so far, g the product being accumulated; both start empty, as
  # in init_pfunc, so that an empty term contributes nothing
  my ($f, $g, $div) = (undef, undef, 0);
  for (my $k = 0; $k < @$values; $k++) {
    my $term = $values->[$k];
    my $atom = ref ($term) ? undef : $term;

    if (defined ($atom) && $atom eq "+") {
      croak "\n\nBad binary arithmetic operator sequence (/+)\n\n\n" if $div;
      $f = defined ($f) ? (defined ($g) ? $f + $g : $f) : $g;
      $g = undef;
      next;
    }
    if (defined ($atom) && $atom eq "*") {
      croak "\n\nBad binary arithmetic operator sequence (/*)\n\n\n" if $div;
      next;  # juxtaposition already multiplies
    }
    if (defined ($atom) && $atom eq "/") {
      croak "\n\nBad binary arithmetic operator sequence (//)\n\n\n" if $div;
      $div = 1;
      next;
    }
    if (defined ($atom) && $atom eq "^") {
      croak "\n\nExponents must appear in the form (F ^ C), with F parenthesized if it is not an atom\n\n\n";
    }
    if (defined ($atom) && $atom eq "const") {
      croak "\n\nIsolated 'const' in an expression\n\n\n" if ++$k >= @$values;
      $term = $values->[$k];
    }

    my $h = $self->parseParams ($term);
    $g = defined ($g) ? ($div ? $g / $h : $g * $h) : $h;
    $div = 0;
  }
  $f = defined ($f) ? (defined ($g) ? $f + $g : $f) : $g;

  return defined ($f) ? $f : 0;
}

# A single name or number. A name is looked up among the grammar's parameters;
# note that params_ returns "" for a name it does not know, so this tests
# whether the value has any length rather than whether it is true -- a
# parameter whose value is 0 is defined, and used to be rejected here.
sub parseAtom {
  my ($self, $atom) = @_;

  my $value = $self->params_ ($atom);
  return $value if length $value;

  return $atom if $atom =~ /^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/;

  croak "\n\nThe parameter '$atom' isn't defined in your grammar!\n\n\n";
}

1
