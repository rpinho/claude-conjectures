"""Survey live NCBI assemblies + long-read RNA runs for candidate species of both conjectures."""
import urllib.request,urllib.parse,json,sys,time,concurrent.futures as cf
C104=["Anthopleura","Nematostella vectensis","Actinia","Exaiptasia","Acropora millepora","Metridium","Actinioidea"]
C297=["Limulus polyphemus","Tachypleus","Carcinoscorpius","Parasteatoda tepidariorum","Ixodes scapularis","Araneae","Scorpiones"]
def get(u):
    for i in range(5):
        try: return json.load(urllib.request.urlopen(u,timeout=40))
        except Exception as e: time.sleep(1+i)
    return {}
def asm(t):
    d=get("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/%s/dataset_report?page_size=200"%urllib.parse.quote(t))
    return [(r['accession'],r['organism']['organism_name'],r['assembly_info']['assembly_level'],r['assembly_stats'].get('total_sequence_length'),r['assembly_stats'].get('contig_n50'),bool(r.get('annotation_info'))) for r in d.get('reports',[])]
def sra(t):
    q='"%s"[Organism] AND "biomol rna"[Properties]'%t
    out={}
    for k,x in (('all',''),('ONT',' AND "oxford nanopore"[Platform]'),('PacBio',' AND "pacbio smrt"[Platform]')):
        d=get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&retmode=json&term="+urllib.parse.quote(q+x))
        out[k]=d.get('esearchresult',{}).get('count'); time.sleep(.4)
    return out
for grp,L in (("c104",C104),("c297",C297)):
    print("##",grp)
    with cf.ThreadPoolExecutor(3) as ex: A=list(ex.map(asm,L))
    for t,a in zip(L,A):
        print("==",t,len(a),"SRA-RNA",sra(t))
        a=[x for x in a if x[2] in("Chromosome","Complete Genome") or len(a)<12]
        for x in a[:25]: print("  ",*x)
