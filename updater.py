"""Refresh one slot of the Northeast DGZ lift viewer from NOAA open data.
usage: python3 updater.py SLOT RUNS_JSON     SLOT = hrrr | hrrr48 | rrfs
Prints CURRENT if the newest complete run is already published, else writes ./out/SLOT/ and
prints one JSON line {"run":..., "files":[{"as":..., "path":...}, ...]} to publish."""
import sys,json,re,os,time,base64,zlib,urllib.request,urllib.error
from datetime import datetime,timedelta,timezone
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
import numpy as np, eccodes as ec
from scipy.ndimage import gaussian_filter,median_filter
SLOTS={'hrrr':('hrrr',1,18),'hrrr48':('hrrr',6,48),'rrfs':('rrfs',6,84)}   # model, run interval, last hour
URL={'hrrr':'https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{d}/conus/hrrr.t{h:02d}z.wrfprsf{f:02d}.grib2',
     'rrfs':'https://noaa-rrfs-ops-pds.s3.amazonaws.com/rrfs.{d}/{h:02d}/rrfs.t{h:02d}z.prslev.3km.f{f:03d}.conus.grib2'}
LEV=np.arange(1000,275,-25); I0,I1,J0,J1=1297,1694,477,982; SHAPE=(1059,1799); PAD=20; SIG=4; SKIP=50; VERSION=3
# field: offset, scale, grid step in 3-km cells
ENC=dict(refc=(-10,.5,1),snow1=(0,.05,1),snow=(0,.2,1),t2=(-40,.6,2),mslp=(950,.4,4),wpk=(0,.5,2),tpk=(-60,.4,2),rhpk=(0,1,2),ppk=(250,5,2),wdgz=(0,.5,2),dgzd=(0,20,2),dgzrh=(0,1,2),slr=(0,.2,2),op1=(0,.01,2),ops=(0,.1,2),bu1=(0,.01,2),bus=(0,.5,2),bua=(0,.1,2),T=(-65,.4,9),RH=(0,1,9),W=(-64,.5,9))
def get(u,r=None):
    for k in range(5):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes=%s-%s'%r} if r else {}),timeout=60).read()
        except Exception as e: err=e; time.sleep(2**k)
    raise RuntimeError(f'{u}: {err}')
def exists(u):
    try: urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=30); return True
    except urllib.error.HTTPError as e:
        if e.code==404: return False
        raise
def parts(m,u): return [u] if m=='hrrr' else [u,u.replace('prslev','2dfld')]
def newest(m,step,last):
    t=datetime.now(timezone.utc).replace(minute=0,second=0,microsecond=0)
    for k in range(1,31):
        x=t-timedelta(hours=k)
        if x.hour%step: continue
        need=lambda f:[u+e for u in parts(m,URL[m].format(d=x.strftime('%Y%m%d'),h=x.hour,f=f)) for e in('','.idx')]
        if not all(map(exists,need(last))): continue
        with ThreadPoolExecutor(8) as p:   # files can arrive out of order, so check every hour
            if all(p.map(exists,[u for f in range(last) for u in need(f)])): return x
def want(v,l,a,m,f):
    k=re.fullmatch(r'(\d+) mb',l)
    if k: return v in('TMP','RH','VVEL','DZDT') and int(k[1]) in LEV
    if (v,l) in (('ASNOW','surface'),('APCP','surface')): return f==0 or a.startswith('0-')
    if (v,l)==('WEASD','surface'): return m=='hrrr' and f>0 and a.startswith('0-')
    return (v,l) in {('REFC','entire atmosphere'),('MSLMA','mean sea level'),('MSLET','mean sea level'),('PRES','surface'),('TMP','2 m above ground')}
def hour(a):
    m,d,h,f=a; L=[]
    for u in parts(m,URL[m].format(d=d,h=h,f=f)):
        ix=[l.split(':') for l in get(u+'.idx').decode().strip().split('\n')]
        for k,r in enumerate(ix):
            l=r[4].split(' (')[0]
            if want(r[3],l,r[5],m,f): L.append((r[3],l,(int(r[1]),next((int(x[1])-1 for x in ix[k+1:] if int(x[1])>int(r[1])),'')),u))
    sl=np.s_[J0-PAD:J1+PAD,I0-PAD:I1+PAD]
    def one(x):
        g=ec.codes_new_from_message(get(x[3],x[2])); ec.codes_set(g,'missingValue',-9999.); assert (ec.codes_get(g,'Ny'),ec.codes_get(g,'Nx'))==SHAPE
        v=ec.codes_get_values(g).reshape(SHAPE)[sl].astype('f4'); ec.codes_release(g); v[v==-9999]=np.nan; return v
    F={}
    with ThreadPoolExecutor(8) as p:
        for (v,l,_,_),b in zip(L,p.map(one,L)): F[v,l]=b
    cut=lambda x,s=1:x[...,PAD:-PAD,PAD:-PAD][...,::s,::s]
    ps3=F['PRES','surface']/100; ps=cut(ps3,2); st=lambda v:np.stack([F.pop((v,f'{p} mb')) for p in LEV])
    T=st('TMP')-273.15; RH=np.clip(st('RH'),0,100)
    # upward motion in microbar/s; RRFS gives w in m/s, so -omega = rho*g*w
    W=-10*st('VVEL') if m=='hrrr' else 10*(LEV[:,None,None]*100/(287.05*(T+273.15)))*9.80665*st('DZDT')
    T,RH,W=(gaussian_filter(x,(0,SIG,SIG)).astype('f4') for x in (T,RH,W))
    low=LEV[:,None,None]>cut(ps3,9); C={n:np.where(low,np.nan,cut(x,9)) for n,x in(('T',T),('RH',RH),('W',W))}
    T,RH,W=(cut(x,2) for x in (T,RH,W))
    P=np.arange(1000,295,-5); k=np.clip((1000-P)//25,0,len(LEV)-2); w=((1000-P)/25-k)[:,None,None].astype('f4'); PP=P[:,None,None]
    t,r,o=(c[k]*(1-w)+c[k+1]*w for c in (T,RH,W))
    n=np.where(PP>ps-SKIP,-1e9,o).argmax(0); at=lambda c:np.take_along_axis(c,n[None],0)[0]
    D=(t<=-12)&(t>=-18)&(PP<=ps); c=D.sum(0); od=np.where(D,o,-1e9).max(0); dz=287.05*(t+273.15)/9.80665*5/PP
    ms=F.get(('MSLMA','mean sea level'),F.get(('MSLET','mean sea level'))); sn=F.get(('ASNOW','surface'))
    sn=np.zeros((J1-J0,I1-I0)) if sn is None else np.nan_to_num(cut(sn))*39.37
    if ('WEASD','surface') in F:   # snowfall with almost no liquid behind it (>100:1) is bad data
        bad=(sn>1)&(sn*25.4>100*np.maximum(cut(F['WEASD','surface']),.01))
        if bad.any(): sn=np.where(bad,median_filter(sn,9),sn)
    # Kuchera snow ratio: warmest temperature from the surface to 500 mb
    t2c=cut(gaussian_filter(F['TMP','2 m above ground'],SIG),2)-273.15
    aloft=np.where((PP<=ps)&(PP>=500),t,-99).max(0); k_=np.maximum(aloft,t2c)+273.15
    slr=np.clip(12+np.where(k_>271.16,2,1)*(271.16-k_),0,30)
    q=F.get(('APCP','surface')); q=np.zeros(ps.shape) if q is None else np.nan_to_num(cut(gaussian_filter(np.nan_to_num(q),2),2))/25.4
    R=dict(slr=slr,_q=q,_snow=(aloft<=1)&(t2c<=1.7),refc=cut(F['REFC','entire atmosphere']),snow=sn,t2=(cut(F['TMP','2 m above ground'],2)-273.15)*1.8+32,mslp=cut(gaussian_filter(ms,6),4)/100,
      wpk=np.maximum(at(o),0),tpk=at(t),rhpk=at(r),ppk=P[n].astype(float),wdgz=np.where(c,np.maximum(od,0),np.nan),dgzd=np.where(D,dz,0).sum(0),dgzrh=np.where(c>0,np.where(D,r,0).sum(0)/np.maximum(c,1),np.nan))
    return f,R,C
ramp=lambda x,a,b:np.clip((np.nan_to_num(x)-a)/(b-a),0,1)
def score(R,hourly):
    """0-1 chance-of-overperforming score for one hour: all three ingredients must coincide, in falling snow."""
    d=ramp(R['dgzd']*3.281,2000,6000); w=ramp(R['wdgz'],3,18); k=ramp(R['slr'],10,20)   # DGZ depth ft, lift in DGZ ub/s, ratio
    return (d*w*k)**(1/3)*ramp(R['dgzrh'],70,85)*(hourly>=.01)*R['_snow']
def bust(R):
    """0-1 chance-of-underperforming score for one hour: the worst of three problems."""
    lift=1-ramp(R['wdgz'],.5,5); dry=1-ramp(R['dgzrh'],50,75); warm=1-ramp(R['slr'],5,10)   # weak lift in DGZ, dry DGZ, low ratio
    return np.maximum(np.maximum(lift,dry),warm)
def enc(R):
    o={}
    for k,a in R.items():
        b,s,_=ENC[k]; v=np.round((a-b)/s); v=np.where(np.isfinite(v),np.clip(v,0,254),255).astype('u1'); o[k]=base64.b64encode(zlib.compress(v.tobytes(),9)).decode()
    return o
def main(slot,runsfile):
    m,step,last=SLOTS[slot]; runs=json.load(open(runsfile)); t=newest(m,step,last)
    if t is None: sys.exit(f'no complete {slot} run found in the last 30 hours')
    d,h=t.strftime('%Y%m%d'),t.hour; rid=f'{d}-{h:02d}'
    old=next((r for r in runs if r['id']==slot),None)
    if old and old.get('v')==VERSION and f"{old['date']}-{old['hour']:02d}">=rid: print('CURRENT',slot,rid); return
    out=os.path.abspath(f'out/{slot}'); os.makedirs(out,exist_ok=True); files=[]; A=[]; B=[]; prev=None; hi=0; pq=None; tot=0; risk=0; fell=0
    def dump(n,L):
        open(f'{out}/{n}.json','w').write('[\n'+',\n'.join(map(json.dumps,L))+'\n]'); files.append({'as':f'data/{slot}/{n}.json','path':f'{out}/{n}.json'})
    with ProcessPoolExecutor(2) as p:
        for f,R,C in p.map(hour,[(m,d,h,f) for f in range(last+1)]):
            R['snow1']=np.maximum(R['snow']-(R['snow'] if prev is None else prev),0); prev=R['snow']; q=R.pop('_q'); R['op1']=score(R,q-(q if pq is None else pq)); R.pop('_snow'); pq=q; tot=tot+R['op1']; R['ops']=tot; s1=R['snow1'][::2,::2]; b1=bust(R); risk=risk+b1*s1; fell=fell+s1; R['bu1']=np.where(s1>=.05,b1,np.nan); R['bua']=risk; R['bus']=np.where(fell>=.5,100*risk/np.maximum(fell,.01),np.nan); hi=max(hi,float(np.nanmax(R['wpk'])))
            A.append(enc(R)); B.append(enc(C))
            if len(A)==4 or f==last: dump(f'm{f//4:02d}',A); A=[]
            if len(B)==12 or f==last: dump(f'p{f//12:02d}',B); B=[]
    assert 1<hi<500,'lift values look wrong'
    new=dict(v=VERSION,id=slot,model=m.upper(),date=d,hour=h,last=last,lev=LEV.tolist(),enc=ENC)
    runs=[r for r in runs if r['id'] in SLOTS and r['id']!=slot]+[new]; runs.sort(key=lambda r:['hrrr','rrfs','hrrr48'].index(r['id']))
    json.dump(runs,open(f'{out}/runs.json','w')); json.dump(runs,open(runsfile,'w')); files.append({'as':'data/runs.json','path':f'{out}/runs.json'})
    print(json.dumps({'run':f'{m.upper()} {rid}Z','files':files}))
if __name__=='__main__': main(*sys.argv[1:3])
