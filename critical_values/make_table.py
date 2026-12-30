"""Joins c0.txt to c4.txt from critical_values.c into critical_values.mat."""
import glob,sys,os
rows=[]
for L in range(5):
    f=f"c{L}.txt"
    if not os.path.exists(f): print("missing",f); continue
    lines=[l.split() for l in open(f)]
    A=[(int(l[1]),l[2:]) for l in lines if l[0]=="A"]; G=[(int(l[1]),l[2:]) for l in lines if l[0]=="G"]
    def thin(X):
        last=X[-1][0]; first=X[0][0]
        return [x for x in X if x[0]==first or x[0]==last or x[0]<=120 or (x[0]<=500 and x[0]%5==0) or x[0]%20==0]
    for k,X in ((1,thin(A)),(2,thin(G))):
        for e,q in X: rows.append(f"{k} {L} 0 {e} "+" ".join(f"{float(v):.3f}" for v in q))
    for l in lines:
        if l[0]=="S": rows.append(f"3 {L} {l[1]} {l[2]} "+" ".join(f"{float(v):.3f}" for v in l[3:]))
out="critical_values.mat"
txt=f"{len(rows)} 7\n"+"\n".join(rows)+"\n"
# plain text: gretl unpacks a .gz matrix file to one fixed temporary file,
# which two sessions running at the same time would share
with open(out,"w") as fh: fh.write(txt)
print(len(rows),"rows",len(txt),os.path.getsize(out))
