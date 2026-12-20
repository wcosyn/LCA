"""Summarise samples.raw written by sprof.cpp: self time by function and source line, and inclusive time by function.

Usage (in the directory with samples.raw, binary built with -g -no-pie -rdynamic): [TOP=n] python3 report.py [binary]
TOP (default 16) is the number of rows of each table.
"""
import sys
import os
import subprocess,collections
TOP=int(os.environ.get('TOP','16'))
BIN=sys.argv[1] if len(sys.argv)>1 else 'obmd_sp'
rows=[l.split() for l in open('samples.raw')]
addrs=sorted({a for r in rows for a in r})
out=subprocess.run(['addr2line','-f','-C','-e',BIN]+addrs,capture_output=True,text=True).stdout.split('\n')
sym={a:out[2*i].split('(')[0] for i,a in enumerate(addrs)}
ln=subprocess.run(['addr2line','-C','-e',BIN]+addrs,capture_output=True,text=True).stdout.split('\n')
line={a:ln[i] for i,a in enumerate(addrs)}
self_=collections.Counter(); selfl=collections.Counter(); incl=collections.Counter(); N=len(rows)
for r in rows:
    fr=[(sym[a],line[a]) for a in r if sym[a] not in('handler','??','')]
    if not fr: continue
    self_[fr[0][0]]+=1; selfl[fr[0][1].split('/')[-1]]+=1
    for f in set(x[0] for x in fr): incl[f]+=1
print("samples",N)
print("self by function")
for f,c in self_.most_common(TOP): print("%5.1f%% %s"%(100*c/N,f[:100]))
print("self by line")
for f,c in selfl.most_common(TOP): print("%5.1f%% %s"%(100*c/N,f))
print("inclusive")
for f,c in incl.most_common(TOP): print("%5.1f%% %s"%(100*c/N,f[:90]))
