#!/usr/bin/perl
# Written: Nick Kent, 3rd Dec 2026

# Usage: perl ReMap_bed_outlier_remover_vxxx
#
# This script takes 6 column Dm6 ReMap type .bed files (ChIP-seq peak locations)
# and checks them against the PartN .sgr of choice (containing genome wide MNase-seq
# read mid point frequency values). You set a $outlier_limit threshold and the script
# re-writes the .bed file excluding any sites/peaks that have outlier freq values in a similar
# window to that you plan to use to plot a CFD.
# It delivers the new .bed file in a time-stamped folder and reports the excluded
# sites/peaks at the command line.
# This script used the core bin mapping routine from the CFD plotter scripts, and seems
# to work, but you should probably treat it as beta.
#
# NOTE Still to do: Error trapping; remove unused CFD script variables.
################################################################################

use strict;
use warnings;
use Cwd;



################################################################################
# SET THE VARIABLES BELOW AS REQUIRED
#
# $bin_size - binning interval of .sgr file in base pairs.
#
# $bin_window - the number of bins you are planning to set as a window for a CFD plot
#
# $outlier_limit- MNase-seq read mid-point frequency above which you consider the
# data to a spurious outlier - e.g. due to repetetive DNA or read dulication.
################################################################################

my $bin_size = 10;
my $bin_window = 120;
my $outlier_limit = 20; #set this to something approapriate to your data
my $outlier_counter =0;

################################################################################
################################################################################
# MAIN PROGRAM 
################################################################################
################################################################################
my $datestring = localtime();
$datestring =~ tr/ /_/;
$datestring =~ tr/:/-/;
print "\n\n*********************************************";
print "\n*****    Out damned outlier, out!     ******";
print "\n*********************************************\n";
print "Started:\t".$datestring."\n";

# define some variables

my $output_dir = $datestring."_outlier_removal_out";

unless (-e cwd."/$output_dir" or mkdir cwd."/$output_dir"){
		die "Unable to create $output_dir\n"
};
# define some variables
my $site_indir_path =cwd;
my $sgr_indir_path =cwd;
my $outdir_path =cwd."/$output_dir";
my $interval_outfile_name;
my $outfile;
my $infile_sgr;
my $infile_siteID;
my $cfd_outfile;
my @line_peak;
my @line_sgr;
my @files_sgr;
my @files_siteID;
my $sgr_size;
my $F_siteID_size;
my %bin_map; 
my $chr_count;
my $descriptor;

print "\nScript will find, and exclude, ChIP-seq peaks associated with binned MNase-seq frequencies in the .sgr file with frequency values exceeding $outlier_limit reads.\n\n";
################################################################################
# Get .bed file and write data write to arrays -
################################################################################

# store input file name in an array
opendir(DIR,$site_indir_path) || die "Unable to access file at: $site_indir_path $!\n";

@files_siteID = readdir(DIR);

# process the input file within siteID_indir_path
foreach $infile_siteID (@files_siteID){    

    # ignore hidden files and only get those ending .bed
    if (($infile_siteID !~ /^\.+/) && ($infile_siteID =~ /.*\.bed/)){
        

print "Found, and processing, $infile_siteID \n";

open(IN, "$site_indir_path/$infile_siteID")
            || die "Unable to open $infile_siteID: $!";
        

        # define new arrays to store required values from the .bed infile

        my @peak_chr; # chr ID
        my @peak_start; # Start of ChIP peak
        my @peak_end;
        my @peak_id;
		my @peak_score; # Score for ChIP peak
		my @peak_strand;
	
	# loop through infile to get values
        while(<IN>){

	    chomp;

	    # split line by delimiter and store elements in an array
            @line_peak = split('\t',$_);

            # store the required data
			push(@peak_chr,$line_peak[0]);
            push(@peak_start,$line_peak[1]);
            push(@peak_end,$line_peak[2]);
            push(@peak_id,$line_peak[3]);
            push(@peak_score,$line_peak[4]);
            push(@peak_strand,$line_peak[5]);#unless closer
        }

	# close in file handle
        close(IN);
	closedir(DIR);
        
        # store sizes of the arrays
        $F_siteID_size = @peak_chr;


print "The .bed file contains: $F_siteID_size ChIP-seq peaks\n";


################################################################################
# Read in the .sgr file values to three enormous arrays
################################################################################


opendir(DIR,$sgr_indir_path) || die "Unable to access file at: $sgr_indir_path $!\n";

@files_sgr = readdir(DIR);

# process the input file within sgr_indir_path
foreach $infile_sgr (@files_sgr){   

# define some arrays that will be reset during each iteration
my @F_cfd_bin;
my @F_cfd_freqsum;
my @R_cfd_bin;
my @R_cfd_freqsum; 

    # ignore hidden files and only get those ending .sgr
    if (($infile_sgr !~ /^\.+/) && ($infile_sgr =~ /.*\.sgr/)){
        
       

print "Found, and processing, $infile_sgr \n";

open(IN, "$sgr_indir_path/$infile_sgr")
            || die "Unable to open $infile_sgr: $!";
        
        # define three new arrays to store the .sgr values from infile
        my @sgr_chr;
        my @sgr_bin;
		my @sgr_freq;
        
        # loop through infile to get values
        while(<IN>){

            chomp;

            # split line by delimiter and store elements in an array
            @line_sgr = split('\t',$_);

            # store the columns we want in the three new arrays
            #altered here to force numeric/string
            push(@sgr_chr,"".$line_sgr[0]);
            push(@sgr_bin,$line_sgr[1]);
			push(@sgr_freq,$line_sgr[2]);
        }
        
        # close in file handle
        close(IN);
	

# store size of bin array
        $sgr_size = @sgr_freq;

print "The .sgr file contains a whopping: $sgr_size bin values\n";


#######################################################################################
# BUILD THE BIN MAP
#######################################################################################

my $map_count = 0; # a counter variable

# Set bottom
$bin_map{$sgr_chr[$map_count]} = 0;

$map_count ++;

# scan through the @sgr_chr array and mark the bins where each new chromsomome starts

until ($map_count == $sgr_size){
  
      if ($sgr_chr[$map_count] ne $sgr_chr[$map_count-1]){
      
      $bin_map{$sgr_chr[$map_count]} = $map_count;
      $map_count ++;
      
      }
      else{
      
	  $map_count ++;
	  
	  }

}
# output the number of chromosome types found as the number of hash keys.
$chr_count = keys %bin_map;

print "Contains values for: $chr_count chromosomes\n";

# NEW BUILD

######################################################################################
# The .bed output file
######################################################################################

# define outfile name and set ending to .bed
		$interval_outfile_name = substr($infile_siteID,0,-4)."_outliers_".$outlier_limit."_limit";
        $outfile = $interval_outfile_name;
        $outfile .= '.bed';

# try and open output file
        open(OUT,"> $outdir_path/$outfile")
             || die "Unable to open $outfile: $!";

print "Have just created $outfile\n";




#######################################################################################
# Find a match between sites and sgr bins
#######################################################################################

# some counter variables
my $site_count = 0; # Counter for each site ID
my $bin_count = 0; # Counter .sgr bin numbers
my $cfd_count = 0; # Counter for the cfd arrays
my $top_limit = 0; # A top limit for $bin_window
my @F_out_chr; # F .sgr output array for chr
my @F_out_bin; # F .sgr output array for bin pos
my @F_out_freq; # F .sgr output array for read freq
my $F_out_size = 0; # Size of F .sgr output arrays
my $i=0; # An iterator variable
my $slice_start=0; #defines a lower bin window position
my $slice_end=0; #defines an upper bin window position
my @window_slice;
my $limit_trigger=0;

until ($site_count == $F_siteID_size){ #until 1

# Use %bin_map to jump to correct region of sgr arrays

$bin_count = (int($peak_start[$site_count]/$bin_size) + $bin_map{$peak_chr[$site_count]}) - 3;

# this looks mad, but it allows me to recycle all the code from the last version, and takes up any
# rounding slack which would come from different $bin_size values

# find an .sgr bin which contains the current site
	until ($peak_chr[$site_count] eq $sgr_chr[$bin_count] &&
	       $peak_start[$site_count] >= $sgr_bin[$bin_count] &&
	       $peak_start[$site_count] <  $sgr_bin[$bin_count +1]){ #until 2

	       
			$bin_count ++;
			


	} #until 2 closer

# now that we've found the match, let's test for outlier values across a window of values and write values to the output file

$slice_start=$bin_count-$bin_window;
$slice_end=$bin_count+$bin_window;
@window_slice = @sgr_freq[$slice_start..$slice_end];

foreach my $freq_test(@window_slice){
    if ($freq_test >$outlier_limit){
        $limit_trigger ++;
    }


    }

if ($limit_trigger>0){
print "Outlier values found within data window surrounding:". $peak_chr[$site_count].", pos:". $peak_start[$site_count]."\n";

$bin_count = 0;
$site_count ++;
$limit_trigger = 0;


}else{


		# this writes out the 6 column tab-delimited .bed
		print(OUT

		$peak_chr[$site_count]."\t".
		$peak_start[$site_count]."\t".
		$peak_end[$site_count]."\t".
		$peak_id[$site_count]."\t".
		$peak_score[$site_count]."\t".
		$peak_strand[$site_count]."\n");

		$site_count++;
		$bin_count = 0;

}




} #until 1 closer


        close(OUT);


}}}}




print "Finished.\n\n";
