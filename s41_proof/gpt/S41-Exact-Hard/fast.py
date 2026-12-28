from endpoint import *
class Fast(Solver):
 def start(self,A,bounds):
  super().start(A,bounds)
  from scipy.optimize._highspy._core import _Highs, HighsLp, MatrixFormat
  from scipy.sparse import csc_matrix
  import numpy as np
  self.h=h=_Highs()
  h.setOptionValue('output_flag',False)
  h.setOptionValue('threads',1)
  h.setOptionValue('presolve','off')
  h.setOptionValue('solver','simplex')
  h.setOptionValue('simplex_strategy',4)
  h.setOptionValue('primal_feasibility_tolerance',1e-9)
  h.setOptionValue('dual_feasibility_tolerance',1e-9)
  h.setOptionValue('simplex_iteration_limit',1000)
  lp=HighsLp()
  X=csc_matrix(self.A)
  m,k=X.shape
  lp.num_col_=k;lp.num_row_=m
  lp.col_cost_=np.zeros(k);lp.col_lower_=np.array([a for a,b in self.box]);lp.col_upper_=np.array([b for a,b in self.box])
  lp.row_lower_=np.full(m,-np.inf)
  lp.row_upper_=self.b
  lp.a_matrix_.format_=MatrixFormat.kColwise
  lp.a_matrix_.start_=X.indptr;lp.a_matrix_.index_=X.indices
  lp.a_matrix_.value_=X.data
  h.passModel(lp)
 def weights(self,f):
  if not f:return super().weights(f)
  import numpy as np
  c=np.zeros(len(self.box))
  for j,v in f.items():c[j]=-v
  h=self.h
  h.changeColsCost(len(c),np.arange(len(c),dtype=np.int32),c)
  h.run()
  if h.modelStatusToString(h.getModelStatus())!='Optimal':return super().weights(f)
  terms=[]
  for j,v in enumerate(h.getSolution().row_dual):
   w=int(round(-v*S))
   if w>0:terms.extend([j,w])
  self.data.append(terms)
  return terms

