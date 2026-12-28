"""Small single-threaded LP interface. Only the candidate multipliers will be trusted after verification."""
import ctypes as C
from ctypes import c_int as I, c_char_p as Str,c_double as F, c_void_p as Ptr
from ctypes import POINTER as P
from pathlib import Path
import os,ctypes.util
from importlib.util import find_spec
def high():
 if os.environ.get('HIGHS_LIB'):return os.environ['HIGHS_LIB']
 if ctypes.util.find_library('highs'):return ctypes.util.find_library('highs')
 return str(Path(next(iter(find_spec('casadi').submodule_search_locations)))/'libhighs.so')
lib=C.CDLL(high())
def func(k,args,t=I):
 f=getattr(lib,'Highs_'+k)
 f.argtypes=args
 f.restype=t
 return f
init=func('create',[],Ptr);free=func('destroy',[Ptr],None)
bopt=func('setBoolOptionValue',[Ptr,Str,I])
iopt=func('setIntOptionValue',[Ptr,Str,I])
sopt=func('setStringOptionValue',[Ptr,Str,Str])
dopt=func('setDoubleOptionValue',[Ptr,Str,F])
load=func('passLp',[Ptr,I,I,I,I,I,F]+[P(F)]*5+[P(I),P(I),P(F)])
sol=func('getSolution',[Ptr]+[P(F)]*4)
opt=func('run',[Ptr]);status=func('getModelStatus',[Ptr])
change=func('changeColCost',[Ptr,I,F])
bound=func('changeColBounds',[Ptr,I,F,F])
update=func('changeRowsBoundsByRange',[Ptr,I,I,P(F),P(F)])
def df(a):return (F*len(a))(*a)
def di(a):return (I*len(a))(*a)
class LP:
 def __init__(self,box,rows):
  h=self.h=init()
  bopt(h,b'output_flag',0)
  iopt(h,b'threads',1)
  sopt(h,b'presolve',b'off')
  dopt(h,b'primal_feasibility_tolerance',1e-9)
  dopt(h,b'dual_feasibility_tolerance',1e-9)
  self.idx={i:k for k,i in enumerate(box)}
  self.keys=list(box)
  n=len(box);m=len(rows)
  ls=[];vs=[];rhs=[];inds=[]
  for row in rows:
   ls.append(len(vs));rhs.append(-row.get(None,0))
   for key,v in row.items():
    if key is not None and abs(v)>1e-11:inds.append(self.idx[key]);vs.append(v)
  lo,hi=zip(*box.values())
  self.lower=df([-1e24]*m)
  self.c={};self.x=(F*n)();self.w=(F*m)()
  ret=load(h,n,m,len(vs),2,1,0,(F*n)(),df(lo),df(hi),self.lower,df(rhs),di(ls),di(inds),df(vs))
  assert ret>=0
 def __del__(self):
  if hasattr(self,'h'):free(self.h)
 def minimize(self,target):
  for key in self.c:
   if key is not None and key not in target:change(self.h,self.idx[key],0)
  for key,v in target.items():
   if key is not None:change(self.h,self.idx[key],v)
  self.c=target
  opt(self.h)
  if status(self.h)!=7:raise ValueError('LP status '+str(status(self.h)))
  sol(self.h,self.x,None,None,self.w)
  return sum(v*(self.x[self.idx[k]]if k is not None else 1)for k,v in target.items())
