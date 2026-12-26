# Step 3b. Alternate the program h with slp.py. Run: python3 shrink.py INPUT OUTPUT SECONDS SEED TARGET
# basin hopping: hop (C program h) at a slightly smaller side, then sequential linear programs
import sys,os,subprocess,numpy as np,time
from slp import *
f,out,T,seed,targ=sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])
rng=np.random.default_rng(seed);t0=time.time();X=run(load(f),60,T=40);best=side(X)+60*maxviol(X);np.savetxt(out,X,fmt='%.17g');print(out,'start %.9f'%best,flush=True)
i=0
while time.time()-t0<T:
    i+=1;d=10**rng.uniform(-5,-2.7);tmp=out+'.t%d'%seed;hs=rng.choice([1.5,3,6])
    subprocess.run(['./h','%.9f'%best,out,'%.1f'%hs,str(seed*1000+i),tmp,'%.9f'%(best-d)],capture_output=True)
    Y=run(load(tmp),14,tr=.01);s=side(Y)+60*maxviol(Y)
    if s<best+2e-5: Y=run(Y,40,tr=1e-3,T=20);s=side(Y)+60*maxviol(Y)
    if s<best-1e-8:
        best=s;X=Y;np.savetxt(out,X,fmt='%.17g');print('%s %.0fs %.9f (to target %+.2e)'%(out,time.time()-t0,best,best-targ),flush=True)
