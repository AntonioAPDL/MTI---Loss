"""Post-validation description. New tabulation only, no fitting or tuning."""
from aggregate import *
v,m=get(6,True)
assert schedule.loc[6,'population']=='Below'
rows=[]
for name in ('Strict','Dense','Trim1','Range'):
 z=v[v[:,1]==methods.index(name)];i=z[:,0].astype(int)
 s=scores('Below',z[:,2:4]/m[i,1,None])
 for k in [0,1,2,3]:
  mask=(m[:,2]==k if k<3 else m[:,2]>=3)
  a=mask[i]; w=z[a,4];h=z[a,3]/m[i[a],1]>=100
  rows.append([name,str(k) if k<3 else '3+',mask.sum(),w@h/mask.sum(),*(w@s[a,3:]/mask.sum())])
t=pd.DataFrame(rows,columns='method tail N reaches content meanOK J'.split())
t.to_csv('out/exploratory_Below.csv',index=False)
print(t.to_string(index=False))
from scipy.stats import beta
for k in [1,2]:print('limit',k,beta.sf(1/101,k,500-k))
