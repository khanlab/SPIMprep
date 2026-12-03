import sys,numpy as np,torch,time,warnings; warnings.filterwarnings("ignore")
from basicpy import BaSiC
c=int(sys.argv[1]); x=np.load(f"s5000_c{c}.npy")
def fit(im):
    b=BaSiC(device="cuda",get_darkfield=False,smoothness_flatfield=1.0); t=time.time(); b.fit(im); return np.asarray(b.flatfield),time.time()-t
ref,t=fit(x); print(f"chan {c}: 5000 images, fit {t:.0f}s, flatfield range {ref.min():.3f}-{ref.max():.3f}",flush=True)
perm=np.random.default_rng(7).permutation(5000)
for n in (2000,1000,500,250):
    fs=[fit(x[np.sort(perm[k*n:(k+1)*n])]) for k in range(2)]
    e=[abs(f/ref-1) for f,_ in fs]; p=abs(fs[0][0]/fs[1][0]-1)
    print(f"chan {c}: n={n}: vs 5000: typical {np.median(e[0])*100:.2f}%/{np.median(e[1])*100:.2f}%, worst 1% of pixels {np.percentile(e[0],99)*100:.2f}%/{np.percentile(e[1],99)*100:.2f}%; two picks vs each other: typical {np.median(p)*100:.2f}%, worst 1% {np.percentile(p,99)*100:.2f}%; fit {fs[0][1]:.0f}s",flush=True)
