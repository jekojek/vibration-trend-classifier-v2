import os,json
from math import log10 as g
def M(a):
 b=sorted(a);n=len(b)
 return b[n//2]if n%2 else(b[n//2-1]+b[n//2])/2
def C(t,v):
 n=len(t);L=[g(x)if 0<x<1e999 else None for x in v]
 V=sorted(x for x in L if x is not None)
 F=set();G=set()
 d=0;k=-1
 for i in range(len(V)-1):
  e=V[i+1]-V[i]
  if e>d:d=e;k=i
 if d>=.15 and k>=0:
  lo=V[:k+1];up=V[k+1:]
  if lo and up and lo[-1]<=g(.3) and lo[-1]-M(up)<=g(.45):
   li=[i for i,x in enumerate(L)if x is not None and x<=lo[-1]]
   if len(li)<=3 and min(li)>0 and max(li)<n-1:G|=set(li)
   else:F=set(li)
 A=[i for i in range(n)if i not in F]
 TA=[t[i]for i in A]
 if len(A)<15 or TA[-1]-TA[0]<14:return'insufficient_data',None
 for j in range(1,len(A)-1):
  a,b,c=L[A[j-1]],L[A[j]],L[A[j+1]]
  if b is None:G.add(A[j])
  elif a is not None and c is not None and abs(b-a)>.8 and abs(b-c)>.8 and abs(a-c)<=.3:G.add(A[j])
 K=[i for i in A if i not in G]
 AP=[p for p,i in enumerate(A)if i not in G]
 T=[t[i]for i in K];Y=[L[i]for i in K];N=len(K)
 def H(k):
  a=AP[k]
  return a>=6 and TA[a-1]-TA[0]>=10 and len(A)-a>=7 and TA[-1]-TA[a]>=14
 def R(g,h,u):
  for i in range(max(0,u-7)):
   if T[i+7]-T[i]>=5:
    w=M(E[i:i+8])
    if abs(w-g)<=.05 and w>h+.12:return True
  return False
 E=[];S=[]
 for i in range(N):
  w=sorted(Y[max(0,i-2):i+3]);E.append(w[len(w)*3//4])
  S.append(M(sorted(Y[max(0,i-2):i+1])))
 q=max(5,N//10);e0=M(E[:q]);e1=M(E[-q:])
 i=0
 while i<N:
  if E[i]>e0+.2:
   j=i
   while j<N and E[j]>e0+.2:j+=1
   pk=max(range(i,j),key=lambda z:Y[z])
   rr=[z for z in range(i,j)if Y[z]>e0+.2]
   if j-i>=4 and T[j-1]-T[i]>=2 and Y[pk]>e1+.2 and pk<.8*N and abs(e1-e0)<=.25 and N-j>=5 and len(rr)>=3 and T[rr[-1]]-T[rr[0]]>=1.5:
    o=(T[rr[0]-1]+T[rr[0]])/2 if rr[0]>0 else T[0]
    a=AP[rr[0]]
    if a>=6 and o-TA[0]>=10 and len(A)-a>=7 and TA[-1]-o>=14:return'spike_recovery',o
   i=j
  else:i+=1
 P=[0]
 for e in E:P.append(P[-1]+e)
 bj=-1;bs=-9
 for j in range(1,N):
  if not H(j):continue
  sh=(P[N]-P[j])/(N-j)-P[j]/j
  if sh>bs:bs=sh;bj=j
 if bj>0:
  mp=M(E[bj:])-M(E[:bj]);lc=M(E[bj:bj+8])-M(E[max(0,bj-8):bj])
  if not(mp>.055 and lc>.04 or mp>.15):bj=-1
 if bj>0:
  th=.015
  if bj>=7:
   h=M(S[bj-3:bj+1])-M(S[bj-7:bj-3])
   if .2*h>th:th=.2*h
  oi=bj;f=0;k=bj
  while k>8:
   if M(S[k-3:k+1])-M(S[k-7:k-3])>th:k-=1;f=0
   else:
    f+=1
    if f==1:oi=k
    if f>=3:break
    k-=1
  else:oi=max(k,1)
  if not H(oi):return'no_change',None
  q=max(1,(N-oi)//4)
  tf=M(E[N-q:])-M(E[N-2*q:N-q]);tr=tf/max(1e-9,T[-1]-T[N-2*q])
  a5=M(E[oi:oi+5]);b5=M(E[-5:]);es=b5-a5
  nn=sum(1 for x in E[oi:]if a5+.25*es<x<b5-.25*es)/max(1,N-oi)
  if tf<=.05 and tr<=.015 and(es<=.15 or nn<=.3):
   if R(M(E[bj:][-8:]),M(E[max(0,oi-8):oi]),oi):return'no_change',None
   return'step_stable',(T[bj-1]+T[bj])/2
  return'sustained_rise',(T[oi-1]+T[oi])/2 if oi>0 else T[0]
 for q in(5,4,3,2):
  s=N-q
  if s<1:continue
  d=Y[max(0,s-8):s]
  if len(d)<3:continue
  h=M(d);tl=Y[s:]
  if M(tl)<=h+.15:continue
  vv=[i for i in range(s,N)if Y[i]>h+.15]
  if len(vv)<2 or len(vv)>5:continue
  if Y[-1]<Y[vv[0]]-.05:return'no_change',None
  if R(M([Y[i]for i in vv]),h,s):return'no_change',None
  z=(TA[AP[vv[0]]-1]+T[vv[0]])/2
  return('insufficient_data',None)if TA[-1]-z<7 else('no_change',None)
 return'no_change',None
def main():
 a=os.environ.get('MAKEFUN_INPUT_DIR','/input');b=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
 os.makedirs(b,exist_ok=True)
 for f in sorted(os.listdir(a)):
  if f.endswith('.in'):
   d=json.load(open(os.path.join(a,f)))
   l,o=C(d['timestamps'],d['values'])
   open(os.path.join(b,f[:-3]+'.out'),'w').write(json.dumps({'label':l,'onset_time':o})+'\n')
main()
