import os,sys,time,glob,mmap,multiprocessing as mp
nw,fo,secs=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3])
D="/nfs/trident3/lightsheet/prado/mouse_app_lecanemab_batch4/raw/tiff_4x/261127_h-AS296F1 Lacanemab 12m e4_abeta 647_cd31 RedX iba1 488- 1x1_19-32-34/"
fs=sorted(glob.glob(glob.escape(D)+"*.tif"))[fo:fo+nw]; tot=mp.Value('q',0)
def w(f):
    m=mmap.mmap(-1,8<<20); mv=memoryview(m); fd=os.open(f,os.O_RDONLY); t0=time.time(); p=0
    while time.time()-t0<secs:
        g=os.preadv(fd,[mv],p); p+=g
        if g<=0: break
        with tot.get_lock(): tot.value+=g
    os.posix_fadvise(fd,0,0,os.POSIX_FADV_DONTNEED)
t=time.time(); ps=[mp.Process(target=w,args=(f,)) for f in fs]; [p.start() for p in ps]; [p.join() for p in ps]; dt=time.time()-t
print(f"one reader per file nw={nw}: {tot.value/1e9:.1f} GB {dt:.1f}s = {tot.value/1e9/dt:.2f} GB/s",flush=True)
