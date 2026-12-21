##
# @file pack_deep.py
# @brief Pack stars and pattern bins into the SSDEEP01 runtime index.
# Combine names.csv, cat.npy, ids.npy and ds.npy into deep.bin with declination-
# ordered stars and lookup offsets.

"""Build the runtime catalog from prepare_catalog.py and build_patterns.py output."""
import numpy as np
import pandas as pd
from build_patterns import cat,pattern,Tree,itertools
names=pd.read_csv('names.csv',low_memory=False).fillna('')
assert len(cat)==len(names)
stars=np.empty(len(cat),dtype=[('xyz','<f4',3),('mag','<f4'),('id','<u4'),('name','S20')])
stars['xyz']=cat
stars['mag']=names.mag
stars['id']=names.id
stars['name']=np.where(names.proper!='',names.proper.str.encode('utf8'), np.where(names.tyc!='',('TYC '+names.tyc).str.encode('ascii'),('AT '+names.id.astype(str)).str.encode('ascii')))
order=stars['xyz'][:,2].argsort()
rank=np.empty(len(cat),dtype='u4')
rank[order]=np.arange(len(cat))
ids=[np.load('ids.npy')]
dist=[np.load('ds.npy')]
# Larger overlapping caps bridge intermediate plate scales.
for n,radius,depth in [(15500,1.65,180000),(4400,3.1,50000),(1700,5,22000)]:
    j=np.arange(n);z=(j+.5)*2/n-1
    r=np.sqrt(1-z*z)
    centers=np.c_[r*np.cos(j*2.39996323),r*np.sin(j*2.39996323),z]
    tree=Tree(cat[:depth])
    _,i=tree.query(centers,120,distance_upper_bound=np.radians(radius))
    i.sort(axis=1)
    a=i[:,list(itertools.combinations(range(9),4))].reshape(-1,4)
    a=np.unique(a[a[:,3]<tree.n].astype('i'),axis=0)
    ids.append(a)
    dist.append(np.concatenate([pattern(cat[p]).astype('f') for p in np.array_split(a,20)]))
ids=np.concatenate(ids);dist=np.concatenate(dist)
quads=np.empty(len(ids),dtype=[('ids','<u4',4),('ratio','<u2',5),('span','<u2')])
quads['ids']=rank[ids]
quads['ratio']=np.rint(65535*dist[:,:5]/dist[:,5:])
quads['span']=np.minimum(65535,np.rint(300000*dist[:,5]))
keys=np.zeros(len(ids),dtype='u4')
for j in [0,1,2,4]: keys=keys*32+(quads['ratio'][:,j]>>11)
offset=np.r_[0,np.bincount(keys,minlength=32**4).cumsum()].astype('<u4')
print(len(stars),len(quads))
with open('deep.bin','wb') as f:
    f.write(b'SSDEEP01')
    np.array([len(stars),len(quads)],dtype='<u4').tofile(f)
    stars[order].tofile(f)
    offset.tofile(f)
    quads[keys.argsort(kind='stable')].tofile(f)
