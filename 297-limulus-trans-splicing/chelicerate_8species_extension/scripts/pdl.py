"""Range-parallel downloader: pdl.py URL OUT [NCONN]. Verifies final size against Content-Length."""
import sys,urllib.request,concurrent.futures as cf,os,time
u,o=sys.argv[1:3]; n=int(sys.argv[3]) if len(sys.argv)>3 else 8
size=int(urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=30).headers['Content-Length'])
C=8<<20; fd=os.open(o+'.part',os.O_CREAT|os.O_RDWR); os.ftruncate(fd,size)
def g(a):
    b=min(a+C,size)-1
    for i in range(12):
        try:
            r=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':f'bytes={a}-{b}'}),timeout=30)
            if r.status!=206: raise IOError(r.status)
            d=r.read()
            if len(d)==b-a+1: os.pwrite(fd,d,a); return
        except Exception: time.sleep(1+i*.5)
    raise SystemExit(f'failed chunk {a}')
t=time.time()
with cf.ThreadPoolExecutor(n) as ex: list(ex.map(g,range(0,size,C)))
os.close(fd); os.rename(o+'.part',o); print(o,size,f'{size/1e6/(time.time()-t):.1f} MB/s',flush=True)
