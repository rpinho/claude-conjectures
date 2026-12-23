"""Genome-free test: are the spliced continuations of the conserved donor (24/24 nt in all four horseshoe crabs) shared
between species? Shared = tails (30 nt) with <=4 mismatches between species, tails seen in >=2 reads per species.
Null = same comparison with each tail shuffled (mononucleotide)."""
import subprocess,glob,json,random,collections as co
random.seed(1);K='AAGTGTCCCAGCAGCCTTCTCAAG';open('data/don0.tsv','w').write(f'd\t{K}\n')
T={};out={}
for sp in ('Lpol','Ttri','Tgig','Crot'):
    f=sorted(glob.glob(f'data/reads/{sp}.*.seq'));o=subprocess.run(['tools/kscan','data/don0.tsv']+f,capture_output=True,text=True)
    c=co.defaultdict(set)
    for l in o.stdout.splitlines():
        _,r,p=l.split('\t');t=r[int(p):int(p)+30]
        if len(t)==30 and 'N' not in t:c[t].add(int(p))
    intr=lambda t:t.startswith('GTAGGTTC')
    # collapse sequencing-error variants (<=2 mm) onto the most supported tail
    keep=[]
    for t,v in sorted(c.items(),key=lambda x:-len(x[1])):
        if intr(t):continue
        for k in keep:
            if sum(a!=b for a,b in zip(k[0],t))<=2:k[1]|=v;break
        else:keep.append([t,set(v)])
    T[sp]=[k[0] for k in keep if len(k[1])>=2]
    out[sp]=dict(reads_scanned=int(o.stderr.split()[-1]),donor_reads_30nt=sum(map(len,c.values())),intron_retained=sum(len(v) for t,v in c.items() if intr(t)),distinct_acceptors_ge2=len(T[sp]),distinct_acceptors_any=len(keep))
mm=lambda a,b:sum(x!=y for x,y in zip(a,b))
S=list(T);pairs={}
for i,a in enumerate(S):
    for b in S[i+1:]:
        r=sum(any(mm(x,y)<=4 for y in T[b]) for x in T[a]);n=sum(any(mm(''.join(random.sample(x,30)),y)<=4 for y in T[b]) for x in T[a] for _ in range(20))/20
        pairs[f'{a}-{b}']=dict(shared=r,of=len(T[a]),vs=len(T[b]),shuffled_mean=n)
json.dump(dict(donor=K,per_species=out,pairs=pairs,tails=T),open('results/horseshoe_acceptor_conservation.json','w'),indent=1)
print(json.dumps(dict(out=out,pairs=pairs),indent=0))
