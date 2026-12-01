"""Explicit binary phase assignment on the unchanged Cartesian edge stencil.

The midpoint of each directional averaging interval is classified separately.
Equality |w|=H0/2 belongs to the brane (f=0); strict exterior belongs to bulk
(f=1). This is a changed quadrature/constitutive representation, not alignment
of both staggered interval families under the old averaging law.
"""
import numpy as np
from scipy import sparse
from optics_diagnostics import CartesianGuide


def binary_fraction(low,high,H):
    return (np.abs((np.asarray(low)+np.asarray(high))/2)>np.asarray(H)/2).astype(float)


class BinaryGuide(CartesianGuide):
    def __init__(self,cfg,assignment='binary_midpoint'):
        if assignment!='binary_midpoint':raise ValueError('Binary guide requires explicit binary_midpoint assignment')
        if cfg['layer_width']!=0 or cfg['thin_fraction']!=0:
            raise ValueError('This authorized binary control is a zero-width uniform guide only')
        super().__init__(cfg,'interval_average')
        lo=self.w-self.vw/2;hi=self.w+self.vw/2
        lo[0]=self.w[0];hi[0]=self.w[0]+self.dw/2
        lo[-1]=self.w[-1]-self.dw/2;hi[-1]=self.w[-1]
        self.fx=binary_fraction(lo,hi,self.H)
        self.fw=binary_fraction(self.w[:-1],self.w[1:],self.H)
        self.assignment=assignment
        self.ix=np.flatnonzero(self.fx>1e-12);self.iw=np.flatnonzero(self.fw>1e-12)
        nr=len(self.ix)+len(self.iw)
        self.m=np.r_[self.rho*self.vw,self.Ib*self.vw[self.ix]*self.fx[self.ix],self.Ib*self.dw*self.fw[self.iw]]
        self.Ex=sparse.coo_matrix((np.ones(len(self.ix)),(self.ix,np.arange(len(self.ix)))),shape=(self.nw,nr)).tocsr()
        self.Ew=sparse.coo_matrix((np.ones(len(self.iw)),(self.iw,len(self.ix)+np.arange(len(self.iw)))),shape=(self.nw-1,nr)).tocsr()
