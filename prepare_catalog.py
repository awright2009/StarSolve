##
# @file prepare_catalog.py
# @brief Prepare the source catalog for narrow-field indexing.
# Merge sky1.gz and sky2.gz, sort by magnitude and write names.csv and the
# corresponding unit vectors in cat.npy.

import numpy as np,pandas as pd
a=pd.concat([pd.read_csv(f'sky{i}.gz',skiprows=0,names=__import__('gzip').open('sky1.gz','rt').readline().strip().split(',') if i==2 else None,usecols=['id','ra','dec','mag','tyc','hip','proper'],low_memory=False) for i in (1,2)]).dropna(subset=['ra','dec','mag']).iloc[1:].sort_values('mag')
a.to_csv('names.csv',index=False)
r,d=np.radians(a.ra.values*15),np.radians(a.dec.values)
xyz=np.array([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)]).T.copy()
np.save('cat.npy',xyz);print(len(a),a.iloc[300000])

