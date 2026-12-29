import sys,time; sys.path.insert(0,"scripts")
from update_catalogues import *
F=open("docs/data/probe2.txt","w")
def say(*a): print(*a); print(*a,file=F,flush=True)
def q(src,out,n=12,**c):
    t=time.time()
    try:
        text=get(VIZIER+"?"+urllib.parse.urlencode({"-source":src,"-out":out,"-out.max":"unlimited",**c},safe="/*<>=,"),tries=1,timeout=150)
        L=[x for x in text.splitlines() if x and not x.startswith("#")]
        say("##",src,c,len(L)-3,"rows",round(time.time()-t,1),"s"); [say("   ",x) for x in L[:n]]
        return L
    except Exception as e: say("##",src,c,"failed",str(e)[:200],round(time.time()-t,1),"s"); return []
q("B/vsx/vsx",VOUT,Name="RR Cae"); q("B/vsx/vsx",VOUT,Name="HU Aqr")
for k in ("*WD*","*HW*","*+E*","E+*"): q("B/vsx/vsx",VOUT,8,Type=k,max="<=17.5",Period=">0")
L=q("B/gcvs/gcvs_cat","GCVS,RAJ2000,DEJ2000,VarType,l_magMax,magMax,u_magMax,l_Min1,Min1,n_Min1,u_Min1,flt,Epoch,Period,M-m/D",10,VarType="E*")
for n in ("RR    Cae","HU    Aqr","V0818 Tau","TX    Cas","RZ    Tau"): say(n,[x for x in L if n[:2] in x and n[-3:] in x][:3])
q("B/gcvs/gcvs_cat","**",6,GCVS="HU Aqr")
q("B/vsx/vsx","Name",3,Type="E*",max="12.5..15.5",Period=">0",Epoch=">0",Name="V*")
q("B/vsx/vsx",VOUT,8,Type="E*",max="<=12.5",Period=">0",Epoch=">0",f_min="Y")
F.close()
