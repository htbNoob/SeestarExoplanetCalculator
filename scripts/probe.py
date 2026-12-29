import sys,urllib.request,json; sys.path.insert(0,"scripts")
from update_catalogues import *
L=[]
for n in ("RR Cae","HU Aqr","NN Ser","DQ Her","UZ For","V2301 Oph","DE CVn","QS Vir","GK Vir","AA Dor","V1828 Aql","IP Peg","U Gem","EX Hya","OY Car","Z Cha","HT Cas","DP Leo","MR Ser","DV Aqr"):
    try:
        for r in vizier(Name=n): L.append(" | ".join(x.strip() for x in r.values()))
    except Exception as e: L.append(n+": "+str(e)[:200])
for u in ("https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=B/vsx/vsx&Name=RR+Cae&-out=Name,Type,max,min,Epoch,Period","https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&Name=RR+Cae&-out=Name","https://www.aavso.org/vsx/index.php?view=api.object&ident=RR+Cae&format=json","https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=json&QUERY=select+top+1+*+from+%22B/vsx/vsx%22"):
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers={**UA,"Origin":"https://htbnoob.github.io"}),timeout=60) as q: L.append(u[:60]+" "+str(q.status)+" CORS "+str(q.headers.get("Access-Control-Allow-Origin"))+" "+q.read(300).decode("utf8","replace").replace("\n"," / "))
    except Exception as e: L.append(u[:60]+" "+str(e)[:200])
open("docs/data/probe.txt","w").write("\n".join(L)+"\n")
