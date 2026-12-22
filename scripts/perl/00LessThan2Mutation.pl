use strict;
if(@ARGV!=2){
	die "perl $0 inFile outFile\n";
}
my $infile=shift;
my $outfile=shift;
open IN, $infile or die $!;
open OUT, ">".$outfile or die $!;
open OUTLENGTH, ">".$outfile."length" or die $!;
$_=<IN>;#skip first line
print OUT $_;
my %hash;
my $oldID;
my $newID;
my $oldSID;
my $newSID;
my $tmpSeq;
my $countfwd=10;#print Seq or not
my $countrev=10;
my $length=0;
my @c;
while(<IN>){
	@c=split;
	my $newSID=$c[0];
	my $newID=$c[1];
	if($newID ne $oldID){
		if($countfwd<=2 and $countrev<=2){
			print OUT $tmpSeq;
		}
		#new Seq
		$oldID=$newID;
		$oldSID=$newSID;
		$countfwd=0;
		$countrev=0;
		if($c[3] eq "fwd"){
			$countfwd++;
		}else{
			$countrev++;
		}
		$tmpSeq=$_;
		$length+=$c[10];
	}else{
		if($c[3] eq "fwd"){
			$countfwd++;
		}else{
			$countrev++;
		}
		$tmpSeq.=$_;
	}
}
$length+=$c[10];
print OUT $tmpSeq;
print OUTLENGTH "length\t",$length,"\n";
