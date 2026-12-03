"""read sample planes across the WHOLE dataset, in blocks vs single planes; save for fitting"""
import sys,os,json,time,numpy as np,glob
sys.path.insert(0,"/tmp/SPIMprep/workflow")
from lib.blaze_tif import BlazeTiff
from skimage.measure import block_reduce
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
import multiprocessing as mp
D="/nfs/trident3/lightsheet/prado/mouse_app_lecanemab_batch4/raw/tiff_4x/261127_h-AS296F1 Lacanemab 12m e4_abeta 647_cd31 RedX iba1 488- 1x1_19-32-34/"
md=json.load(open("/tmp/SPIMprep/sub-AS296F1/micr/sub-AS296F1_sample-brain_acq-blaze4x_SPIM.json"))
n=int(sys.argv[1]); nw=int(sys.argv[2]); seed=int(sys.argv[3])
R={}
with ThreadPoolExecutor(64) as ex:
    P={(t,c):D+md["tile_files"][str(t)][c] for t in range(80) for c in range(3)}
    R=dict(zip(P,ex.map(BlazeTiff,P.values())))
idx=[(t,z) for t in range(80) for z in range(2501)]
sel=np.random.default_rng(seed).choice(len(idx),n,replace=False); idx=[idx[i] for i in sorted(sel)]
def f(a):
    c,t,z=a; x=(R[(t,c)].read(z,z+1)[0]*np.float32(.5)).astype(np.uint16).astype(np.float32); return block_reduce(x,(4,4),np.mean)
o=[(c,k) for k in range(n) for c in range(3)]; o=[o[i] for i in np.random.default_rng(1).permutation(len(o))]
out=[np.empty((n,640,109),np.float32) for _ in range(3)]
t=time.time()
with ProcessPoolExecutor(nw,mp_context=mp.get_context('fork')) as ex:
    for (c,k),im in zip(o,ex.map(f,[(c,*idx[k]) for c,k in o],chunksize=4)): out[c][k]=im
dt=time.time()-t; gb=len(o)*2560*434*2/1e9
print(f"{n} per channel, {nw} workers: {gb:.1f} GB in {dt:.1f}s = {gb/dt:.2f} GB/s",flush=True)
if len(sys.argv)>4:
    for c in range(3): np.save(f"{sys.argv[4]}_c{c}.npy",out[c])
