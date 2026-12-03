"""pure NFS read speed: nfsread.py workers z_slab zstart mode(buf|direct) seconds order(inter|seq)"""
import os,sys,time,glob,mmap,multiprocessing as mp,resource
nw,slab,z0,mode,secs,order=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5]),sys.argv[6]
D="/nfs/trident3/lightsheet/prado/mouse_app_lecanemab_batch4/raw/tiff_4x/261127_h-AS296F1 Lacanemab 12m e4_abeta 647_cd31 RedX iba1 488- 1x1_19-32-34/"
fs=sorted(glob.glob(glob.escape(D)+"*.tif")); P=2560*434*2; S=slab*P//4096*4096
nslab=40
if order=="inter": tasks=[(f,(z0*P+k*S)//4096*4096) for k in range(nslab) for f in fs]
else: tasks=[(f,(z0*P+k*S)//4096*4096) for f in fs for k in range(nslab)]
nxt=mp.Value('q',0); tot=mp.Value('q',0); start=mp.Barrier(nw+1); t_end=mp.Value('d',0)
def w():
    m=mmap.mmap(-1,S); mv=memoryview(m); m[:]=b'\1'*S
    fds={}
    fl=os.O_RDONLY|(os.O_DIRECT if mode=='direct' else 0)
    start.wait(); t0=time.time()
    while time.time()-t0<secs:
        with nxt.get_lock(): i=nxt.value; nxt.value+=1
        if i>=len(tasks): break
        f,o=tasks[i]; fd=os.open(f,fl)
        p=0
        while p<S:
            g=os.preadv(fd,[mv[p:min(S,p+(8<<20))]],o+p)
            if g<=0: break
            p+=g
            with tot.get_lock(): tot.value+=g
        os.posix_fadvise(fd,0,0,os.POSIX_FADV_DONTNEED); os.close(fd)
ps=[mp.Process(target=w) for _ in range(nw)]
[p.start() for p in ps]; start.wait(); t=time.time(); [p.join() for p in ps]; dt=time.time()-t
ru=resource.getrusage(resource.RUSAGE_CHILDREN)
print(f"w={nw} slab={slab} {mode} {order}: {tot.value/1e9:.1f} GB {dt:.1f}s = {tot.value/1e9/dt:.2f} GB/s  cpu_cores={(ru.ru_utime+ru.ru_stime)/dt:.1f}",flush=True)
