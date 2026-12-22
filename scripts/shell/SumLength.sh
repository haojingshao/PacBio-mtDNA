
awk '{print $2,$11}' $1 |uniq |perl -ane '@c=split;$length+=$c[1];END{print $length}'
