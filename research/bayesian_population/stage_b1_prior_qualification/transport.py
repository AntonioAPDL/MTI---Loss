"""Read-only joint-population unit/reflection transport, without a new draw."""
import math
import numpy as np
from ..distributions import MixtureDraw

def affine(prefix,shift,scale):
 if not np.isfinite([shift,scale]).all() or scale<=0:raise ValueError('finite positive affine unit change')
 p=prefix.p.transformed(shift,scale)
 return MixtureDraw(np.asarray(prefix.w)/math.fsum(prefix.w),prefix.theta,prefix.v,prefix.domain,offset=p.offset,scale=p.anchor)

def reflect(prefix):
 if prefix.domain!='real':raise ValueError('positive-offset reflection outside declared family')
 return dict(global_center=-prefix.g,mixture=MixtureDraw(np.asarray(prefix.w)/math.fsum(prefix.w),-np.asarray(prefix.theta),prefix.v,'real',offset=-prefix.p.offset,scale=prefix.p.anchor))
