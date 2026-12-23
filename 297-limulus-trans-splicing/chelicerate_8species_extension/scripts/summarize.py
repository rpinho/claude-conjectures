"""Combine per-species junction files -> results/cross_species.json. Cross-species hub/acceptor homology by sequence."""
import json,os,glob,itertools,random,math
random.seed(7)
N={'Lpol':('Limulus polyphemus','Xiphosura','GCA_047678235.1','SRR2616680'),'Ttri':('Tachypleus tridentatus','Xiphosura','GCA_004210375.1','DRR345812'),'Tgig':('Tachypleus gigas','Xiphosura','GCA_014155125.1','SRR11233738'),'Crot':('Carcinoscorpius rotundicauda','Xiphosura','GCA_011833715.1','SRR14663353'),'Ptep':('Parasteatoda tepidariorum','Araneae (Theridiidae)','GCA_982258835.1','SRR23434848'),'Abru':('Argiope bruennichi','Araneae (Araneidae)','GCA_947563725.1','SRR11610571'),'Udiv':('Uloborus diversus','Araneae (Uloboridae)','GCA_026930045.1','SRR19626865'),'Isca':('Ixodes scapularis','Ixodida (tick)','GCA_016920785.2','SRR30691972')}
def fisher(a,b,c,d):  # one-sided greater
    lc=lambda n,k:math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
    n1,n2,k=a+b,c+d,a+c
    return sum(math.exp(lc(n1,x)+lc(n2,k-x)-lc(n1+n2,k)) for x in range(a,min(n1,k)+1) if k-x<=n2)
mm=lambda a,b:sum(x!=y for x,y in zip(a,b))
out=[];G={}
for s,(n,cl,ga,run) in N.items():
    f=f'results/junctions_{s}.json'
    if not os.path.exists(f): out.append(dict(species=n,status='NOT_COMPLETED'));continue
    d=json.load(open(f));r=d['summary'];b,h=r['BTB'],r['HK']
    good=[j for j in d['junctions'] if j['kind']=='BTB' and j['cls']=='inter' and j['offsets']>=2 and not j['junction_contiguous_in_genome']];G[s]=good
    out.append(dict(species=n,clade=cl,assembly=ga,rna_run=run,reads_scanned=r['reads'],btb_loci=b['loci_scanned'],btb=b,housekeeping=h,fisher_p_interchrom_btb_vs_hk=fisher(b['inter'],b['junctions']-b['inter'],h['inter'],h['junctions']-h['inter']),hubs=r['hubs'],hubs_ge3_partners=sum(x['n_inter']>=3 for x in r['hubs'])))
P={}
for a,b in itertools.combinations(G,2):
    A={j['tail24'] for j in G[a]};B={j['tail24'] for j in G[b]}
    if not A or not B: continue
    sh=[(x,y) for x in A for y in B if mm(x,y)<=3]
    nul=sum(mm(''.join(random.sample(x,24)),y)<=3 for x in A for y in B for _ in range(20))/20
    DA={j['donor24'] for j in G[a]};DB={j['donor24'] for j in G[b]}
    P[f'{a}-{b}']=dict(interchrom_acceptors=[len(A),len(B)],shared_acceptors_le3mm=len({x for x,_ in sh}),shuffled_null_mean=nul,shared_hub_donors_le3mm=len({x for x in DA if any(mm(x,y)<=3 for y in DB)}),hub_donors=[len(DA),len(DB)])
ag={k:json.load(open(f'results/junctions_{k}.json'))['summary']['BTB'].get('ag_vs_nonag_ge2reads') for k in G}
json.dump(dict(conjecture='c/297',question='Is interchromosomal BTB-zinc-finger trans-splicing conserved across chelicerates?',species=out,pairwise=P,horseshoe_genome_free=json.load(open('results/horseshoe_acceptor_conservation.json')) if os.path.exists('results/horseshoe_acceptor_conservation.json') else None),open('results/cross_species.json','w'),indent=1)
print('species loci donors junc cis far inter C2H2/inter seqs | HK inter/junc | P | hubs>=3 | AG:nonAG inter')
for o in out:
    if 'btb' not in o: print(o);continue
    b,h=o['btb'],o['housekeeping'];k=[x for x in N if N[x][0]==o['species']][0]
    print(k,b['loci_scanned'],b['donors_spliced'],b['junctions'],b['cis'],b['far_same_chrom'],b['inter'],f"{b['inter_c2h2']}/{b['inter']}",b['inter_target_seqs'],'|',f"{h['inter']}/{h['junctions']}",'|',f"{o['fisher_p_interchrom_btb_vs_hk']:.1e}",'|',o['hubs_ge3_partners'],'|',ag[k],'| cisC2H2',b['cis_c2h2'],'HKagC2H2',h['inter_c2h2'])
    for x in o['hubs'][:3]: print('    ',x['donor24'],x['donor'],'inter',x['n_inter'],'c2h2',x['c2h2'],'seqs',x['n_target_seqs'],'cis',x['n_cis'],'reads',x['reads'],'id',x['btb_identity_to_limulus'])
print(json.dumps(P,indent=0))
