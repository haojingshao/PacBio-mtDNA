use strict;
if(@ARGV!=2){
	die "perl $0 in out\n";
}
my $in=shift;
my $out=shift;

print "运行中\n";

open IN, $in or die $!;
open OUT, ">".$out or die $!;

my %mis;
my %misTwo;
my %del;
my %delTwo;
my %ins;
my %insTwo;

my $header = <IN>; 
while(<IN>){
	my @c=split;
	if($c[2] eq "mismatch"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]\t$c[6]";
		if (not exists $mis{$key}){
			$mis{$key}=$c[3];# for rev and fwd
		}else{
			$misTwo{$key}=1;
			delete $mis{$key};
		}
	}
	if($c[2] eq "insertion"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]";
		if (not exists $ins{$key}){
			$ins{$key}=$c[3];
		}else{
			$insTwo{$key}=1;
			delete $ins{$key};
		}
	}
	if($c[2] eq "deletion"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]\t$c[6]";
		if (not exists $del{$key}){
			$del{$key}=$c[3];
		}else{
			$delTwo{$key}=1;
			delete $del{$key};
		}
	}
}
close IN;
open IN, $in or die $!;
open OUT, ">$out" or die $!;
print OUT <IN>; 
while(<IN>){
	my @c=split;
	if($c[2] eq "mismatch"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]\t$c[6]";
		if (not exists $misTwo{$key}){
			print OUT $_;
		}
	}
	if($c[2] eq "insertion"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]";
		if (not exists $insTwo{$key}){
			print OUT $_;
		}
	}
	if($c[2] eq "deletion"){
		my $key="$c[1]\t$c[2]\t$c[4]\t$c[5]\t$c[6]";
		if (not exists $delTwo{$key}){
			print OUT $_;
		}
	}
}
close IN;
close OUT;
print "运行完成，输出文件：$out\n";