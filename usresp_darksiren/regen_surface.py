import sys,time,json,pickle
sys.path.insert(0,'src'); sys.path.insert(0,'scripts')
import numpy as np
import run_host_misspecification_sensitivity_surface as m
t=time.time()
out=m.run_experiment(replicates=200,seed=20261029,bootstrap_resamples=100)
print(type(out), len(out) if hasattr(out,'__len__') else '', time.time()-t)
pickle.dump(out,open('/tmp/claude-0/-home-claude/528af2a1-7524-573b-9ff1-dd2b97925754/scratchpad/regen_surface.pkl','wb'))
