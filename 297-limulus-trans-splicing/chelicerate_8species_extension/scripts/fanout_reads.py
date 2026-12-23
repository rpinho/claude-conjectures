"""Genome-free screen: is the Limulus donor exon 3' end conserved, and does it fan out, in the other species' reads?
Exact/near-exact 24-mer donor search needs conservation, so also translate reads and look for the BTB peptide core."""
import subprocess,sys,glob,collections as co
K='AAGTGTCCCAGCAGCCTTCTCAAG'
import itertools
rows=[(K,K)]+[(K[:i]+b+K[i+1:],K[:i]+b+K[i+1:]) for i in range(24) for b in 'ACGT' if b!=K[i]]
open('data/don1.tsv','w').write(''.join(f'{a}\t{b}\n' for a,b in rows))
for sp in sys.argv[1:]:
    f=sorted(glob.glob(f'data/reads/{sp}.*.seq'))
    if not f: continue
    o=subprocess.run(['tools/kscan','data/don1.tsv']+f,capture_output=True,text=True)
    c=co.defaultdict(co.Counter)
    for l in o.stdout.splitlines():
        k,r,p=l.split('\t');t=r[int(p):]
        if len(t)>=24:c[k][t[:12]]+=1
    print(sp,o.stderr.strip(),{k:(sum(v.values()),len(v),v.most_common(4)) for k,v in c.items()})
