"""Independent boundary and stable-selection checks before data construction."""
import numpy as np
from build_datasets import select_bins,positions

rng=np.random.default_rng(7)
for res,flank in [(1000,2000),(10000,0)]:
    bs=np.arange(0,4000000,res);be=bs+res
    for gstart,gend in [(0,1000),(10000,10001),(9999,10000),(10000,20000),(1000,3900000)]+[
        (int(s),int(s+l)) for s,l in zip(rng.integers(0,3000000,40),rng.integers(1,900000,40))]:
        for tss in [gstart,gend]:
            got,n=select_bins(gstart,gend,tss,bs,be,flank)
            expected=[i for i in range(len(bs)) if be[i]>max(0,gstart-flank) and bs[i]<gend+flank]
            expected=sorted(expected,key=lambda i:(abs((int(bs[i])+int(be[i]))/2-tss),int(bs[i]),int(be[i])))
            assert n==len(expected) and got.tolist()==expected[:256]
            pos=positions(gstart,gend,tss,bs[got],be[got])
            for j,i in enumerate(got):
                overlap=max(0,min(int(be[i]),gend)-max(int(bs[i]),gstart))/int(be[i]-bs[i])
                assert np.isclose(pos[j,2],overlap,atol=1e-7)
            assert np.all(pos[:,2]>=0) and np.all(pos[:,2]<=1)
print('PASS: 180 boundary/random gene-window cases, both TSS ends, stable nearest-256 selection and bin-overlap denominator')
