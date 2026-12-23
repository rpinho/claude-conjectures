import json,glob,subprocess,random,collections as co
random.seed(3);R={}
for s,run in (('Isca','SRR34872353'),('Udiv','SRR19626862'),('Tgig','SRR11233735'),('Crot','SRR14663349')):
    J=json.load(open(f'results/junctions_{s}.json'))['junctions']
    I=[j for j in J if j['kind']=='BTB' and j['cls']=='inter' and j['offsets']>=2 and not j['junction_contiguous_in_genome']]
    hk=sorted({j['donor24'] for j in J if j['kind']=='HK' and j['offsets']>=2})
    P={}
    for n,j in enumerate(I): P[f'J{n}']=j['donor24'][-12:]+j['tail24'][:12]
    for n,j in enumerate(I):
        for m in range(5): P[f'C{n}_{m}']=random.choice(hk)[-12:]+j['tail24'][:12]   # highly expressed HK donor + same acceptor
    open(f'data/rep/{s}.tsv','w').write(''.join(f'{a}\t{b}\n' for a,b in P.items()))
    f=[x for x in glob.glob(f'data/rep/{s}.*.seq')]
    if not f: continue
    o=subprocess.run(['tools/kscan',f'data/rep/{s}.tsv']+f,capture_output=True,text=True)
    c=co.Counter(l.split('\t')[0] for l in o.stdout.splitlines())
    R[s]=dict(run=run,reads=int(o.stderr.split()[-1]),junctions_tested=len(I),replicated=sum(k[0]=='J' for k in c),reads_on_junctions=sum(v for k,v in c.items() if k[0]=='J'),control_probes=5*len(I),control_hit=sum(k[0]=='C' for k in c),control_reads=sum(v for k,v in c.items() if k[0]=='C'))
    print(s,R[s])
json.dump(R,open('results/replication.json','w'),indent=1)
