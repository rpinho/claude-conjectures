"""Fetch the Limulus chr10 BTB donor exon neighbourhood (published donor CM106010.1:31707669, minus) and list ORFs."""
import urllib.request,re
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text"
D=31707669
s=urllib.request.urlopen(E+f"&id=CM106010.1&seq_start={D-60}&seq_stop={D+1500}&strand=2",timeout=60).read().decode()
s=''.join(s.split('\n')[1:]).upper()
i=len(s)-60   # exon ends at s[:i]; donor dinucleotide s[i:i+2]
print("exon 3' 40nt:",s[i-40:i],"| intron:",s[i:i+20]); assert s[i:i+2]=="GT"
C=dict(zip((a+b+c for a in"TCAG" for b in"TCAG" for c in"TCAG"),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
for ph in range(3):
    e=s[:i]; e=e[(len(e)-ph)%3:len(e)-ph]
    p=''.join(C.get(e[k:k+3],'X') for k in range(0,len(e)-2,3)); o=p.split('*')[-1]
    print("phase",ph,len(o),o)
open('data/limulus_donor_region.fa','w').write('>lp_chr10_donor_exon_end=%d\n%s\n'%(i,s))
