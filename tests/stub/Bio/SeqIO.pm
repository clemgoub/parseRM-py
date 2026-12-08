# Stand-in so that parseRM.pl loads without BioPerl.
# parseRM.pl only uses Bio::SeqIO in sub Nrem, which it never calls.
package Bio::SeqIO;
1;
