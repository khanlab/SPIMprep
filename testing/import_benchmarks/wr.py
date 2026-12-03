import os,sys,time,mmap,multiprocessing as mp
nw,mode,gb=int(sys.argv[1]),sys.argv[2],float(sys.argv[3]); S=64<<20; n=int(gb*1e9/S/nw)
def w(k):
    m=mmap.mmap(-1,S); m[:]=os.urandom(1<<20)*64
    fl=os.O_WRONLY|os.O_CREAT|(os.O_DIRECT if mode=='direct' else 0)
    for i in range(n):
        fd=os.open(f"ddtest/{k}_{i}",fl,0o644); os.writev(fd,[m])
        if mode=='fsync': os.fsync(fd)
        os.close(fd)
os.makedirs("ddtest",exist_ok=True)
t=time.time(); ps=[mp.Process(target=w,args=(k,)) for k in range(nw)]; [p.start() for p in ps]; [p.join() for p in ps]; a=time.time()-t
os.sync(); b=time.time()-t
g=n*nw*S/1e9; print(f"write {mode} nw={nw}: {g:.0f}GB {a:.1f}s={g/a:.2f} GB/s; incl sync {b:.1f}s={g/b:.2f} GB/s",flush=True)
