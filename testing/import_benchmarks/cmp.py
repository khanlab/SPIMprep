import zarr,numpy as np,sys,glob
from concurrent.futures import ProcessPoolExecutor
S="/tmp/claude-1041934180/s/360080330054/scratchpad/"
b="work/sub-AS296F1/micr/sub-AS296F1_sample-brain_acq-blaze4x_"
A=S+"run_base/"+b+"desc-flatcorr_SPIM.zarr"; B=S+"run_same/"+b+"desc-flatcorr_SPIM.zarr"
def f(a):
    t,c,z=a; x=zarr.open_array(A,mode='r')[t,c,z:z+256].astype(int); y=zarr.open_array(B,mode='r')[t,c,z:z+256].astype(int); d=abs(x-y)
    return (d>0).sum(), d.max(), d.size, (d>1).sum(), x.max()
sh=zarr.open_array(A,mode='r').shape; print(sh, zarr.open_array(B,mode='r').shape)
with ProcessPoolExecutor(16) as ex: r=np.array(list(ex.map(f,[(t,c,z) for t in range(sh[0]) for c in range(3) for z in range(0,sh[2],256)])))
print("differing voxels",r[:,0].sum(),"of",r[:,2].sum(),"| max diff",r[:,1].max(),"| diff>1:",r[:,3].sum())
