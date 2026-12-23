"""analyze.py SPECIES GENOME.fa : donor discovery at BTB (lola/ttk-type) loci + housekeeping control, junction mapping.
Rules (fixed before looking at any non-Limulus species):
 donor    = exact 24-mer ending at an exon edge followed by genomic GT, unique in the genome
 BTB set  = every GT from inside the BTB hit to 8 kb downstream; HK set = miniprot CDS 3' edges followed by GT
 spliced  = read tail >=30 nt whose first 12 nt differ from the genomic continuation at >=4 positions
 junction = tail first 24-mer occurs exactly ONCE in the genome, preceded by AG
 cis      = same chromosome+strand, 0<distance<=500 kb; inter = different sequence; far = anything else on same sequence
 supported= >=2 reads with different start offsets
"""
import sys,subprocess,re,json,collections as co,os
sp,fa=sys.argv[1:3]; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(W); T=f'data/work/{sp}'; os.makedirs('data/work',exist_ok=True)
rcT=str.maketrans('ACGTacgtNn','TGCATGCANN'); rc=lambda s:s[::-1].translate(rcT)
if not os.path.exists(fa+'.fai'): subprocess.check_call(['samtools','faidx',fa])
L={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(fa+'.fai')}
if not os.path.exists(T+'.gff') or os.path.getsize(T+'.gff')==0:
    # align in <=0.9 Gb chunks of whole sequences: one 2 Gb index passes the host's 12 GiB per-process limit
    ch=[[]];tot=0
    for c,n in L.items():
        if tot and tot+n>9e8: ch.append([]);tot=0
        ch[-1].append(c);tot+=n
    with open(T+'.gff.tmp','w') as o:
        for n,cs in enumerate(ch):
            open(T+'.reg','w').write('\n'.join(cs));cf=f'{T}.chunk.fa'
            with open(cf,'w') as w: subprocess.check_call(['samtools','faidx',fa,'-r',T+'.reg'],stdout=w)
            g=subprocess.check_output(['tools/miniprot/miniprot','-t','7','-N','300','--outs=0.2','--outc=0.3','-p','0.2','--gff',cf,'data/queries.faa'],text=True,stderr=open(T+'.mp.log','a'))
            o.write(g.replace('ID=MP',f'ID=C{n}MP').replace('Parent=MP',f'Parent=C{n}MP'))
            os.remove(cf)
    os.rename(T+'.gff.tmp',T+'.gff')
def reg(rs):   # list of (c,s0,e0) -> seqs (+ strand)
    out=[]
    for i in range(0,len(rs),500):
        x=subprocess.check_output(['samtools','faidx',fa]+[f'{c}:{a+1}-{b}' for c,a,b in rs[i:i+500]],text=True)
        out+=[''.join(e.split('\n')[1:]).upper() for e in x.split('>')[1:]]
    return out
M=[];C=co.defaultdict(list)
for l in open(T+'.gff'):
    if l[0]=='#':continue
    f=l.rstrip().split('\t');at=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
    if f[2]=='mRNA': M.append(dict(id=at['ID'],q=at['Target'].split()[0],qs=int(at['Target'].split()[1]),qe=int(at['Target'].split()[2]),rank=int(at['Rank']),idn=float(at['Identity']),score=int(f[5]),c=f[0],s=int(f[3])-1,e=int(f[4]),st=f[6]))
    elif f[2]=='CDS': C[at['Parent']].append((int(f[3])-1,int(f[4])))
btb=[m for m in M if m['q']=='lp_donorBTB' and m['qe']-m['qs']>=80 and m['idn']>=.35]
best={}
for m in M:
    if m['q'].startswith('HK_') and m['rank']==1 and m['idn']>=.4 and m['score']>best.get(m['q'],{'score':0})['score']: best[m['q']]=m
hk=list(best.values())
# ---- donors
D={};R=[];meta=[]
for i,m in enumerate(btb):
    a,b=(max(0,m['s']),min(L[m['c']],m['e']+8000)) if m['st']=='+' else (max(0,m['s']-8000),m['e'])
    R.append((m['c'],a,b));meta.append(('BTB',i,m,a,b))
for i,m in enumerate(hk):
    for a,b in C[m['id']]:
        if m['st']=='+' and b<m['e']: R.append((m['c'],b-40,b+40));meta.append(('HK',i,m,b-40,b+40))
        if m['st']=='-' and a>m['s']: R.append((m['c'],a-40,a+40));meta.append(('HK',i,m,a-40,a+40))
ok=[k for k,(c,a,b) in enumerate(R) if a>=0 and b<=L[c]]; R=[R[k] for k in ok];meta=[meta[k] for k in ok]
for (kind,i,m,a,b),s in zip(meta,reg(R)):
    if m['st']=='-': s=rc(s)
    ps=[x.start() for x in re.finditer('(?=GT)',s) if x.start()>=60] if kind=='BTB' else ([40] if s[40:42]=='GT' else [])
    for p in ps:
        k=s[p-24:p]
        if len(k)<24 or 'N' in k: continue
        pos=a+p if m['st']=='+' else b-p      # genomic coord of the exon/intron boundary
        D.setdefault(k,[]).append((kind,i,m['c'],m['st'],pos,s[p:p+30]))
D={k:v[0] for k,v in D.items() if len({(x[2],x[3],x[4]) for x in v})==1}
def gscan(ks):
    open(T+'.k','w').write('\n'.join(ks)); H=co.defaultdict(list)
    for l in subprocess.check_output(['tools/gscan',T+'.k',fa],text=True).splitlines():
        k,c,st,p,pr=l.split('\t');H[k].append((c,st,int(p) if st=='+' else int(p)+24,pr))
    return H
open(T+'.donors','w').write(''.join(f'{k}\t{k}\n' for k in D))
reads=sorted(f'data/reads/{f}' for f in os.listdir('data/reads') if f.startswith(sp+'.') and f.endswith('.seq'))
p=subprocess.run(['tools/kscan',T+'.donors']+reads,capture_output=True,text=True); nread=int(p.stderr.split()[-1])
S=co.defaultdict(lambda:co.defaultdict(set));cont=co.Counter()
for l in p.stdout.splitlines():
    k,r,o=l.split('\t');o=int(o);t=r[o:];g=D[k][5]
    if len(t)<30: continue
    if sum(x!=y for x,y in zip(t[:12],g))<4: cont[k]+=1;continue
    if 'N' in t[:24]: continue
    S[k][t[:24]].add((o,t))
H=gscan(sorted({t for k in S for t in S[k]}|{k for k in S}))
S={k:v for k,v in S.items() if len(H[k])==1}
J=[];unm=co.Counter();AGc=co.Counter()
for k in S:
    kind,i,c,st,pos,_=D[k]
    for t,rd in S[k].items():
        h=H.get(t,[]); 
        if len(h)!=1: unm[(kind,'absent' if not h else 'multi')]+=1;continue
        hc,hs,hp,pr=h[0]
        d=(hp-pos)*(1 if st=='+' else -1)
        cl='inter' if hc!=c else ('cis' if hs==st and 0<d<=500000 else 'far')
        n2=len({o for o,_ in rd})>=2
        if n2: AGc[(kind,cl,pr=='AG')]+=1
        if pr!='AG': unm[(kind,'nonAG')]+=1;continue
        J.append(dict(kind=kind,gene=(btb if kind=='BTB' else hk)[i]['q']+(f"#{i}" if kind=='BTB' else ''),donor=[c,st,pos],donor24=k,acceptor=[hc,hs,hp],tail24=t,cls=cl,dist=d if hc==c else None,reads=len(rd),offsets=len({o for o,_ in rd}),read=max((x for _,x in rd),key=len)))
# contiguous-genome check of every inter junction (12+12) and C2H2 content of acceptor exon
JJ=[j for j in J if j['cls']!='cis']
H2=gscan(sorted({j['donor24'][-12:]+j['tail24'][:12] for j in JJ})) if JJ else {}
for j in JJ: j['junction_contiguous_in_genome']=len(H2.get(j['donor24'][-12:]+j['tail24'][:12],[]))
CD=dict(zip((a+b+c for a in"TCAG" for b in"TCAG" for c in"TCAG"),"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
Z=re.compile('C.{2,4}C.{12}H.{3,5}H')
def zf(s):
    for f in range(3):
        if Z.search(''.join(CD.get(s[k:k+3],'X') for k in range(f,len(s)-2,3)).split('*')[0]): return True
    return False
rr=[(j['acceptor'][0],j['acceptor'][2],min(L[j['acceptor'][0]],j['acceptor'][2]+600)) if j['acceptor'][1]=='+' else (j['acceptor'][0],max(0,j['acceptor'][2]-600),j['acceptor'][2]) for j in J]
for j,s in zip(J,reg(rr) if rr else []): j['c2h2_open']=zf(s if j['acceptor'][1]=='+' else rc(s))
sup=[j for j in J if j['offsets']>=2]
def summ(kind):
    x=[j for j in sup if j['kind']==kind]; c=co.Counter(j['cls'] for j in x)
    good=[j for j in x if j['cls']=='inter' and not j['junction_contiguous_in_genome']]
    return dict(loci_scanned=len(btb) if kind=='BTB' else len(hk),donors_spliced=len({j['donor24'] for j in x}),junctions=len(x),cis=c['cis'],far_same_chrom=c['far'],inter=len(good),inter_reads=sum(j['reads'] for j in good),cis_reads=sum(j['reads'] for j in x if j['cls']=='cis'),inter_c2h2=sum(j['c2h2_open'] for j in good),cis_c2h2=sum(j['c2h2_open'] for j in x if j['cls']=='cis'),inter_target_seqs=len({j['acceptor'][0] for j in good}),ag_vs_nonag_ge2reads={c:[AGc[(kind,c,True)],AGc[(kind,c,False)]] for c in('cis','far','inter')},unplaced_tails={b:n for (a,b),n in unm.items() if a==kind})
res=dict(species=sp,genome=fa,reads=nread,BTB=summ('BTB'),HK=summ('HK'))
hub=co.defaultdict(list)
for j in sup:
    if j['kind']=='BTB' and j['cls']=='inter' and not j['junction_contiguous_in_genome']: hub[tuple(j['donor'])].append(j)
res['hubs']=[dict(donor=k,btb_identity_to_limulus=btb[int(v[0]['gene'].split('#')[1])]['idn'],n_inter=len(v),n_target_seqs=len({j['acceptor'][0] for j in v}),c2h2=sum(j['c2h2_open'] for j in v),reads=sum(j['reads'] for j in v),n_cis=sum(1 for j in sup if j['donor24']==v[0]['donor24'] and j['cls']=='cis'),donor24=v[0]['donor24']) for k,v in sorted(hub.items(),key=lambda x:-len(x[1]))]
json.dump(dict(summary=res,junctions=J),open(f'results/junctions_{sp}.json','w'),indent=1)
print(json.dumps(res,indent=1)[:3500])
