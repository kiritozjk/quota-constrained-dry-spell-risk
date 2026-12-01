import numpy as np, matplotlib.pyplot as plt
n=21;t=np.arange(n);iso=(t+10)%n;W=np.ones((n,n));
for i in t: W[i,(i//7)*7:(i//7+1)*7]=0;W[i,iso[i]]=0
A=W.copy();B=W.copy();A[t,t]=1;B[t,iso]=1
fig,ax=plt.subplots(1,3,figsize=(9,3.45));
for a,M,s in zip(ax,[W,A,B],['Raw: 21/21','A: 0/21','B: 21/21']):
 a.imshow(M,cmap='gray',vmin=0,vmax=1,interpolation='nearest');a.set(title=s,xlabel='Date',xticks=[0,6,13,20],xticklabels=[1,7,14,21],yticks=[0,6,13,20],yticklabels=[1,7,14,21]);
ax[0].set_ylabel('Member');fig.tight_layout();fig.savefig('figure.pdf');plt.close(fig)
