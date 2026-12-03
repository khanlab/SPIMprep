"""random spots of the full output, recomputed independently from tifs (tifffile-free check of reader is done via raw bytes of tifffile pages)"""
import json,glob,sys,numpy as np,zarr,tifffile
from skimage.transform import resize
sys.path.insert(0,"/tmp/SPIMprep/workflow")
from lib.blaze_tif import BlazeTiff
S="/tmp/claude-1041934180/s/360080330054/scratchpad/run_full/"
D="/nfs/trident3/lightsheet/prado/mouse_app_lecanemab_batch4/raw/tiff_4x/261127_h-AS296F1 Lacanemab 12m e4_abeta 647_cd31 RedX iba1 488- 1x1_19-32-34/"
b=S+"work/sub-AS296F1/micr/"
md=json.load(open(glob.glob(S+"bids/sub-*/micr/*SPIM.json")[0])); a=zarr.open_array(glob.glob(b+"*flatcorr_SPIM.zarr")[0],mode='r')
F=[resize(np.load(glob.glob(b+f"*basicmodels/stain-{s}/profiles.npz")[0])["flatfield"].astype(np.float32),(2560,434),order=1,preserve_range=True).astype(np.float32) for s in ("Abeta","CD31","Iba1")]
G=[resize(np.load(glob.glob(b+f"*basicmodels/stain-{s}/profiles.npz")[0])["darkfield"].astype(np.float32),(2560,434),order=1,preserve_range=True).astype(np.float32) for s in ("Abeta","CD31","Iba1")]
r=np.random.default_rng(5); bad=0; n=0; nz=0
todo=[(t,c,int(r.integers(2501))) for t in range(80) for c in range(3)]
for t,c,z in todo:
    raw=BlazeTiff(D+md["tile_files"][str(t)][c]).read(z,z+1)[0]
    e=np.clip(((raw*np.float32(.5)).astype(np.uint16).astype(np.float32)-G[c])/F[c],0,65535).astype(np.uint16)
    g=a[t,c,z]; bad+=(e!=g).sum(); n+=g.size; nz+=g.any()
print(a.shape,"planes checked",len(todo),"voxels differing",bad,"of",n,"non-empty planes",nz)
