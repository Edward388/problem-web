import sys,time; sys.path.insert(0,sys.argv[1]); import net4
for s in sys.argv[2:]:
    t=time.time(); sub=[(int(x[0]),int(x[1])) for x in s.split(',')]
    nC,pc,cl=net4.build({r:1.0 for r in sub}); print(s,nC,len(pc),round(time.time()-t,2),flush=True)
