import itertools
import numpy as np
from scipy.stats import rankdata
def exact_signed_rank(values):
    # Round solely to remove floating-point noise, then enumerate sign flips.
    x=np.round(np.asarray(values,dtype=float),8);x=x[x!=0]
    if not len(x):return 0.,1.
    ranks=rankdata(abs(x),method='average');obs=abs(float(np.dot(np.sign(x),ranks)))
    signs=np.array(list(itertools.product([-1.,1.],repeat=len(x))))
    dist=abs(signs@ranks);p=float(np.mean(dist>=obs-1e-12))
    w=float(min(ranks[x>0].sum(),ranks[x<0].sum()))
    return w,p
