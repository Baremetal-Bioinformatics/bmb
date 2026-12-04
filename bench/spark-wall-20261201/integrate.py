#!/usr/bin/env python3
"""Integrate HA outlet-13 power over the #94 batch windows (timeline.tsv, UTC; HA rows in PST = UTC-8)."""
import csv, datetime as dt
rows=[]
for line in open(__import__('os').path.join(__import__('os').path.dirname(__file__),'ha-outlet13-20261201.tsv')):
    if line.startswith(('#','local')): continue
    t,w=line.split('\t'); h,m,s=t.split(':')
    rows.append(((int(h)+8)*3600+int(m)*60+float(s), float(w)))
rows.sort()
def ts(x): h,m,s=x.split(':'); return int(h)*3600+int(m)*60+float(s)
def hold(a,b):  # sample-and-hold: each reading holds until the next
    e=0
    for (t0,w0),(t1,_) in zip(rows,rows[1:]+[(1e9,0)]):
        lo,hi=max(a,t0),min(b,t1)
        if hi>lo: e+=w0*(hi-lo)
    return e/3600
def interp(t):
    for (t0,w0),(t1,w1) in zip(rows,rows[1:]):
        if t0<=t<=t1: return w0 if t1==t0 else w0+(w1-w0)*(t-t0)/(t1-t0)
def trap(a,b,step=1.0):
    e=0;t=a
    while t<b:
        d=min(step,b-t); e+=(interp(t)+interp(t+d))/2*d; t+=d
    return e/3600
W={'idle-quick':('17:54:00.886','17:59:00.889',None),'quick':('17:59:00.890','18:14:00.277',1209),
   'idle-tier0':('18:14:00.278','18:19:00.281',None),'tier0':('18:19:00.282','18:34:17.649',11),
   'idle-tier1':('18:34:17.651','18:39:17.654',None),'tier1':('18:39:17.655','19:14:58.216',6),
   'idle-tail':('19:14:58.218','19:19:58.220',None)}
print('window\tseconds\tWh_hold\tWh_trap\tavg_W\truns\tWh_per_run_hold\tWh_per_run_trap')
for k,(a,b,n) in W.items():
    a,b=ts(a),ts(b); h,t=hold(a,b),trap(a,b)
    print(f'{k}\t{b-a:.1f}\t{h:.3f}\t{t:.3f}\t{h*3600/(b-a):.1f}\t{n or ""}\t'+(f'{h/n:.4f}\t{t/n:.4f}' if n else '\t'))
