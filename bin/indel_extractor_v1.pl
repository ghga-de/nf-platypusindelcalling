#!/usr/bin/env perl
#
# Copyright (c) 2018 German Cancer Research Center (DKFZ).
#
# Distributed under the MIT License (license terms are at https://github.com/DKFZ-ODCF/IndelCallingWorkflow).
#
# By Ivo Buchhalter
# Hard coded script to extract indels in the snv pipeline
# Extracts: somatic indels -> indels_PID_somtatic_indels_conf_?_to_10.vcf
#           somatic coding indels -> indels_PID_somatic_coding_indels_conf_?_to_10.vcf
# optionally: germline coding indels -> indels_PID_germline_coding_indels_conf_?_to_10.vcf


# Modified 2026-12 @kubranarci: optional extra output (--passout) of somatic indels kept by a support filter
# based on tumour alt reads and VAF, with rescue of well-supported calls below --minconf (HG008 benchmark)
# Modified 2026-08-12 @kubranarci: I/O error detection (issue #43): a read error makes <FH> return undef
# just like EOF, so each read loop is followed by an explicit ->error check, and closes are checked
# (failed zcat/tabix pipes only show up in the exit status reported by close)

use strict;
use warnings;
use IO::Handle;

# Issue #43: a write error on STDOUT (e.g. disk full) is only reported when STDOUT is closed
END { CORE::close(STDOUT) or do { print STDERR "Error writing to STDOUT: $!\n"; $? ||= 1 } }
use Getopt::Long;

my $infile;
my $minconf=8;
my $region = 0;
my $somout;
my $funcout;
my $ncout;
my $germlineout;
my $bgzip = "bgzip";
my $tabix = "tabix";
# Support filter, written to --passout (the conf_*_to_10 outputs are not changed): keep a somatic indel if
#   (A) CONFIDENCE >= minconf and tumour NV >= minalt and tumour NV/NR >= minvaf, or
#   (B) rescueconf <= CONFIDENCE < minconf and tumour NV >= rescuealt and tumour NV/NR >= rescuevaf.
# Kept calls with a non-PASS FILTER get FILTER=PASS; the original filter is moved to INFO/PLATYPUS_FILTER.
my $passout;
my $minalt = 8;
my $minvaf = 0.1;
my $rescueconf = 4;
my $rescuealt = 15;
my $rescuevaf = 0.2;
GetOptions (	"infile=s"	 		=> \$infile,		# vcf file, can be bgzipped
				"minconf=i"			=> \$minconf,		# minimum confidence score
				"region=s"			=> \$region,		# file with the region when only a region should be extracted
				"somout=s"			=> \$somout,		# Outputfile for somatic indels
				"funcout=s"			=> \$funcout,		# Outputfile for functional somatic indels
				"ncout=s"			=> \$ncout,			# Outputfile for non coding RNAS
				"germlineout=s"		=> \$germlineout,	# germline coding indels
				"bgzip=s"			=> \$bgzip,
				"tabix=s"			=> \$tabix,
				"passout=s"			=> \$passout,		# Outputfile for somatic indels kept by the support filter
				"minalt=i"			=> \$minalt,		# (A) minimum tumour alt reads (FORMAT/NV)
				"minvaf=f"			=> \$minvaf,		# (A) minimum tumour VAF (NV/NR)
				"rescueconf=i"		=> \$rescueconf,	# (B) lowest CONFIDENCE that can be rescued
				"rescuealt=i"		=> \$rescuealt,	# (B) minimum tumour alt reads
				"rescuevaf=f"		=> \$rescuevaf		# (B) minimum tumour VAF
) or die "Could not get the options!\n";
if(defined $passout && $rescueconf > $minconf){die "--rescueconf ($rescueconf) must not be larger than --minconf ($minconf)\n";}

if($region ne "0" && (!-f $region || $infile !~ /\.gz$/ || !-f $infile.".tbi")){die "region-file: $region is not a valid file or, infile: $infile is not zipped or there is no index for the infile $infile.tbi\n";}
if(!-f $infile){die "The provided infile: $infile is not a valid file\n";}
if(-f $infile && $infile =~ /\.gz$/){open(IN, "zcat $infile |") or die "Could not run zcat on $infile: $!\n";}
else{open(IN, "<$infile") or die "Could not open the infile: $infile\n";}

if($region ne "0"){print "Region file provided: $region\n";}

open(SOM, ">$somout") or die "Could not open the file $somout\n";
open(COD, ">$funcout") or die "Could not open the file $funcout\n";
open(NCO, ">$ncout") or die "Could not open the file $ncout\n";
if (defined $germlineout)
{
	open(GER, ">$germlineout") or die "Could not open the file $germlineout\n";
}
if (defined $passout)
{
	open(PAS, ">$passout") or die "Could not open the file $passout\n";
}

my $head;
while(<IN>)
{
	chomp;
	$head=$_;
	last if($_ =~ /^#CHR/);
}
die "Error reading $infile: $!\n" if (\*IN)->error;  # issue #43
# we stop after the header, so zcat may get SIGPIPE (issue #43)
close(IN) or (($? & 127) == 13) or die "Error reading header of $infile: " . ($! || "exit status " . ($? >> 8)) . "\n";

my @head=split("\t", $head);
my %col;


my $i = 0;
while($i < @head)
{
	if($head[$i] eq "EXONIC_CLASSIFICATION"){$col{"EXONIC_CLASSIFICATION"} = $i; print "EXONIC_CLASSIFICATION in column ", $i+1,"\n";}
	if($head[$i] eq "ANNOVAR_FUNCTION"){$col{"ANNOVAR_FUNCTION"} = $i; print "ANNOVAR_FUNCTION in column ", $i+1,"\n";}
	if($head[$i] eq "CLASSIFICATION"){$col{"CLASSIFICATION"} = $i; print "CLASSIFICATION in column ", $i+1,"\n";}
	if($head[$i] eq "CONFIDENCE"){$col{"CONFIDENCE"} = $i; print "CONFIDENCE in column ", $i+1,"\n";}
	if($head[$i] eq "REGION_CONFIDENCE"){$col{"REGION_CONFIDENCE"} = $i; print "REGION_CONFIDENCE in column ", $i+1,"\n";}
	if($head[$i] eq "FORMAT"){$col{"FORMAT"} = $i;}
	if($head[$i] eq "TUMOR"){$col{"TUMOR"} = $i;}
	$i++;
}
if (defined $passout)
{
	die "Support filter: no FORMAT or TUMOR column in the header of $infile\n" if(!defined $col{"FORMAT"} || !defined $col{"TUMOR"});
	print "Support filter: (A) CONFIDENCE >= $minconf, NV >= $minalt, VAF >= $minvaf; (B) CONFIDENCE $rescueconf to ", $minconf-1, ", NV >= $rescuealt, VAF >= $rescuevaf; tumour in column ", $col{"TUMOR"}+1, "\n";
}

# tumour alt reads (NV) and depth (NR) from the tumour genotype column; first value if there are several
sub tumour_support
{
	my ($line) = @_;
	my @keys = split(":", $line->[$col{"FORMAT"}]);
	my @vals = split(":", $line->[$col{"TUMOR"}]);
	my %fmt;
	@fmt{@keys} = @vals;
	my $nv = (defined $fmt{"NV"} && $fmt{"NV"} ne ".") ? (split(",", $fmt{"NV"}))[0] : 0;
	my $nr = (defined $fmt{"NR"} && $fmt{"NR"} ne ".") ? (split(",", $fmt{"NR"}))[0] : 0;
	return ($nv, $nr);
}

# 1 if the call passes the support filter (A or B)
sub passes_support
{
	my ($line) = @_;
	my $conf = $line->[$col{"CONFIDENCE"}];
	my ($nv, $nr) = tumour_support($line);
	my $vaf = $nr > 0 ? $nv / $nr : 0;
	return 1 if($conf >= $minconf && $nv >= $minalt && $vaf >= $minvaf);
	return 1 if($conf >= $rescueconf && $conf < $minconf && $nv >= $rescuealt && $vaf >= $rescuevaf);
	return 0;
}

# the line for the support-filter output: FILTER=PASS, Platypus' filter moved to INFO/PLATYPUS_FILTER
sub pass_line
{
	my @l = @_;
	if($l[6] ne "PASS" && $l[6] ne ".")
	{
		(my $orig = $l[6]) =~ s/;/,/g;
		$l[7] = ($l[7] eq "." || $l[7] eq "") ? "PLATYPUS_FILTER=$orig" : $l[7].";PLATYPUS_FILTER=$orig";
		$l[6] = "PASS";
	}
	return join("\t", @l);
}

print SOM $head, "\n";
print COD $head, "\n";
print NCO $head, "\n";
if (defined $passout)
{
	print PAS $head, "\n";
}
if (defined $germlineout)
{
	print GER $head, "\n";
}

if($region ne "0"){open(IN, "$tabix $infile -B $region |") or die "Could not open the file with tabix and regions\n";}
elsif($infile =~ /\.gz$/){open(IN, "zcat $infile |") or die "Could not run zcat on $infile: $!\n";}
else{open(IN, "<$infile") or die "Could not open the infile: $infile\n";}

while(<IN>)
{
	chomp;
	next if($_ =~ /^#/);
	my @line = split("\t", $_);
	if (defined $germlineout && $line[$col{"REGION_CONFIDENCE"}] >= $minconf && ($line[$col{"CLASSIFICATION"}] eq "germline" || $line[$col{"CLASSIFICATION"}] eq "SNP_support_germline") && ($line[$col{"ANNOVAR_FUNCTION"}] eq "exonic" || $line[$col{"ANNOVAR_FUNCTION"}] =~ /splicing/) && $line[$col{"ANNOVAR_FUNCTION"}] !~ /ncRNA_exonic/)
	{
		print GER $_, "\n";
	}
	if(defined $passout && $line[$col{"CLASSIFICATION"}] eq "somatic" && passes_support(\@line)){print PAS pass_line(@line), "\n";}
	next if($line[$col{"CONFIDENCE"}] < $minconf);
	if($line[$col{"CLASSIFICATION"}] eq "somatic"){print SOM $_, "\n";}
	if($line[$col{"CLASSIFICATION"}] eq "somatic" && $line[$col{"ANNOVAR_FUNCTION"}] !~ /ncRNA/ && ($line[$col{"ANNOVAR_FUNCTION"}] =~ /exonic/ || $line[$col{"ANNOVAR_FUNCTION"}] =~ /splicing/)){print COD $_, "\n";}
	if($line[$col{"CLASSIFICATION"}] eq "somatic" && ($line[$col{"ANNOVAR_FUNCTION"}] =~ /ncRNA_exonic/ || $line[$col{"ANNOVAR_FUNCTION"}] =~ /ncRNA_splicing/)){print NCO $_, "\n";}
}
die "Error reading $infile: $!\n" if (\*IN)->error;  # issue #43

close(IN) or die "Error reading $infile: " . ($! || "exit status " . ($? >> 8)) . "\n";  # issue #43
close(SOM) or die "Error writing $somout: $!\n";
close(COD) or die "Error writing $funcout: $!\n";
close(NCO) or die "Error writing $ncout: $!\n";
if (defined $germlineout)
{
	close(GER) or die "Error writing $germlineout: $!\n";
}
if (defined $passout)
{
	close(PAS) or die "Error writing $passout: $!\n";
}

