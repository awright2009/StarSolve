import numpy as np,itertools
from scipy.spatial import cKDTree as Tree
cat=np.load('cat.npy')
def pattern(p):
 d=np.stack([np.linalg.norm(p[:,i]-p[:,j],axis=1) for i,j in itertools.combinations(range(4),2)],axis=1)
 d.sort(axis=1)
 return d
if __name__=='__main__':
 tree=Tree(cat[:800000])
 n=62000
 j=np.arange(n)
 z=(j+.5)*2/n-1
 r=np.sqrt(1-z*z)
 centers=np.c_[r*np.cos(j*2.39996323),r*np.sin(j*2.39996323),z]
 choices=np.array(list(itertools.combinations(range(9),4)))
 sets=[]
 for part in np.array_split(centers,20):
  d,i=tree.query(part,120,distance_upper_bound=np.radians(.86))
  i.sort(axis=1)
  a=i[:,choices].reshape(-1,4)
  sets.append(a[a[:,3]<tree.n].astype('i'))
 a=np.unique(np.concatenate(sets),axis=0)
 print(len(a),flush=True)
 np.save('ids',a)
 ds=np.concatenate([pattern(cat[part]).astype('f') for part in np.array_split(a,50)])
 np.save('ds',ds)
