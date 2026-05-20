#!/usr/bin/perl

use warnings;
use strict;
use IO::File;
my %transcripts;

#file with transcript ids to keep in first column (such as the abundance file)
my $inFh = IO::File->new( $ARGV[0] ) || die "can't open file\n";
while( my $line = $inFh->getline )
{
    chomp($line);
    my @F = split("\t",$line);
    $transcripts{$F[0]} = 1;
}
close($inFh);

#GTF file - output lines that match the transcript ids above
my $count=0;
$inFh = IO::File->new( $ARGV[1] ) || die "can't open file\n";
while( my $line = $inFh->getline )
{
    chomp($line);
    my @F = split("\t",$line);
    if($line =~ /^#/){
        print $line . "\n";
        next;
    }
    if($line =~ /transcript_id "([^"]+)"/){
        if(defined($transcripts{$1})){
            print $line . "\n";
        } else {
            if($F[2] eq "transcript"){
                $count++;
            }
        }
    }
}
close($inFh);
print STDERR "removed " . $count ." transcripts\n";
