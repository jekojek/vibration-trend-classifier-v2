import os,json
from math import log10 as g
def m(a):
 a=sorted(a);return a[len(a)//2]
def C(t,v):
 L=[g(x)for x in v];n=len(L)
 s=sorted(L);d=0;k=-1
 for i in range(n-1):
  e=s[i+1]-s[i]
  if e>d:d=e;k=i
 F=set()
 if d>=.15 and k>=0:
  lo=s[:k+1];up=s[k+1:]
  if lo and up and lo[-1]<=.3 and lo[-1]<=.45*m(up) and len(lo)<=.6*n and len(lo)>3:
   li=[i for i,x in enumerate(L) if x<=lo[-1]]
   ui=[i for i,x in enumerate(L) if x>lo[-1]]
   if not(max(li)<min(ui) and len(ui)>=15 and t[ui[-1]]-t[ui[0]]>=14):F=set(li)
 A=[i for i in range(n)if i not in F]
 TA=[t[i]for i in A]
 if len(A)<15 or TA[-1]-TA[0]<14:return'insufficient_data',None
 G=set()
 for j in range(1,len(A)-1):
  a,b,c=L[A[j-1]],L[A[j]],L[A[j+1]]
  if abs(b-a)>.8 and abs(b-c)>.8 and abs(a-c)<.3:G.add(A[j])
 K=[i for i in A if i not in G]
 T=[t[i]for i in K];Y=[L[i]for i in K];N=len(K)
 E=[]
 for i in range(N):
  w=sorted(Y[max(0,i-4):i+1]);E.append(w[len(w)*3//4])
 S=[]
 for i in range(N):
  w=sorted(Y[max(0,i-2):i+1]);S.append(w[len(w)//2])
 q=max(5,N//10);e0=m(E[:q]);e1=m(E[-q:])
 i=0
 while i<N:
  if E[i]>e0+.2:
   j=i
   while j<N and E[j]>e0+.2:j+=1
   pk=max(range(i,j),key=lambda z:Y[z])
   rr=[z for z in range(i,j)if Y[z]>e0+.2]
   if j-i>=4 and T[j-1]-T[i]>=2 and Y[pk]>e1+.2 and pk<.8*N and abs(e1-e0)<=.25 and N-j>=5 and len(rr)>=3 and T[rr[-1]]-T[rr[0]]>=1.5:
    k=i
    while k>0 and E[k-1]>e0+.05:k-=1
    return'spike_recovery',(T[k-1]+T[k])/2 if k>0 else T[0]
   i=j
  else:i+=1
 P=[0]
 for e in E:P.append(P[-1]+e)
 bj=-1;bs=-9
 for j in range(6,N-6):
  if T[j-1]-T[0]<10 or T[-1]-T[j]<14:continue
  sh=(P[N]-P[j])/(N-j)-P[j]/j
  if sh>bs:bs=sh;bj=j
 if bj>0:
  bb=-1;sb=-9
  for j in range(max(6,bj-10),min(N-6,bj+11)):
   if T[j-1]-T[0]<10 or T[-1]-T[j]<14:continue
   sh=(P[N]-P[j])/(N-j)-P[j]/j
   mp=m(E[j:])-m(E[:j]);lc=m(E[j:j+8])-m(E[max(0,j-8):j])
   if (mp>.055 and lc>.04 or mp>.15) and sh>sb:sb=sh;bb=j
  bj=bb
 if bj>0:
   pl=m(E[:bj]);ql=m(E[bj:]);ret=False
   for i in range(0,bj-7):
    if T[i+7]-T[i]>=5:
     w=m(E[i:i+8])
     if abs(w-ql)<=.05 and w>pl+.12:ret=True;break
   if ret:return'no_change',None
   oi=bj;f=0;k=bj
   while k>8:
    if m(S[k-4:k])-m(S[k-8:k-4])>.03:k-=1;f=0
    else:
     f+=1
     if f==1:oi=k
     if f>=3:break
     k-=1
   if k<=8:oi=max(k,1)
   q=max(1,(N-oi)//4)
   q3=m(E[N-2*q:N-q]);q4=m(E[N-q:])
   tf=q4-q3;tr=tf/max(1e-9,T[-1]-T[N-2*q]);fr=(T[bj]-T[oi])/max(1e-9,T[-1]-T[oi])
   if fr<=.30 and tf<=.10 and tr<=.015:return'step_stable',(T[bj-1]+T[bj])/2
   return'sustained_rise',(T[oi-1]+T[oi])/2 if oi>0 else T[0]
 bj2=-1;bs2=-9
 for j in range(6,N-1):
  if T[j-1]-T[0]<10:continue
  sh=(P[N]-P[j])/(N-j)-P[j]/j
  if sh>bs2:bs2=sh;bj2=j
 if bj2>0 and 2<=N-bj2<=5:
  mid=(T[bj2-1]+T[bj2])/2
  if T[-1]-mid<7 and m(E[bj2:])-m(E[:bj2])>.055 and m(E[-2:])>=m(E[bj2:bj2+2])-.1:
   ql=m(E[bj2:]);ret=False
   for i in range(0,bj2-7):
    if T[i+7]-T[i]>=5 and abs(m(E[i:i+8])-ql)<=.05 and m(E[i:i+8])>m(E[:bj2])+.12:ret=True;break
   if not ret:return'insufficient_data',None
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
