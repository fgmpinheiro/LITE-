"""PPP GPS de estação fixa. Nenhuma solução externa entra no filtro."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import csv
from datetime import date
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import motor as m
from mares import deslocamento

ROOT=Path(__file__).resolve().parent
XYZ=np.array([4985392.763,-3954993.281,-428437.967])
ENU=m.frame(*m.geographic(XYZ[None,:])[:2])[0]
L1,L2=m.C/1575.42e6,m.C/1227.60e6
A,B=m.GAMMA/(m.GAMMA-1),-1/(m.GAMMA-1)
DRY=2.30  # partição nominal; estado estimado é ZTD
def unit(v):
    return v/m.NORM(v)[...,None]

def dot(a,b):
    return np.sum(a*b,axis=-1)

def antex(day):
    result={}
    for block in (ROOT/'antenas.atx').read_text(encoding='latin1').split('START OF ANTENNA')[1:]:
        ls=block.split('END OF ANTENNA')[0].splitlines()
        name=next((l for l in ls if 'TYPE / SERIAL NO' in l),'')
        if name.startswith('LEIAX1203+GNSS  NONE'):
            key=-1
        elif name[20:21]=='G':
            key=int(name[21:23])-1
        else: continue
        def epoch(l):
            return date(*map(int,l.split()[:3]))
        if any(('VALID FROM' in l and epoch(l)>day) or ('VALID UNTIL' in l and epoch(l)<day) for l in ls): continue
        freq={}
        for k,line in enumerate(ls):
            if 'START OF FREQUENCY' in line and line.strip()[:3] in ('G01','G02'):
                freq[line.strip()[:3]]=np.array(list(map(float,ls[k+1][:60].split()+ls[k+2].split()[1:])))/1000
        if len(freq)==2:
            result[key]=A*freq['G01']+B*freq['G02']
    return result

def sun(day,t):
    # Direção solar aproximada em ECEF, usada só para a atitude nominal GPS.
    d=(day-date(2000,1,1)).days-.5+(t-15)/86400
    g=np.radians(357.529+.98560028*d)
    lon=np.radians(280.459+.98564736*d+1.915*np.sin(g)+.020*np.sin(2*g))
    eps=np.radians(23.439-.00000036*d)
    eci=np.column_stack([np.cos(lon),np.cos(eps)*np.sin(lon),np.sin(eps)*np.sin(lon)])
    return m.rotate(eci,-np.radians(280.46061837+360.98564736629*d))

def antennas(day,t,j,sat,los,el,cal):
    z=-unit(sat)
    y=unit(np.cross(z,sun(day,t)))
    x=np.cross(y,z)
    rec=cal[-1]
    rec_offset=ENU.T@np.array([rec[1],rec[0],rec[2]+.002])
    pc=-dot(los,rec_offset)+np.interp(90-np.degrees(el),5*np.arange(len(rec)-3),rec[3:])
    nadir=np.degrees(np.arccos(np.clip(dot(-los,z),-1,1)))
    for sv in np.unique(j):
        k=j==sv
        p=cal[sv]
        shift=x[k]*p[0]+y[k]*p[1]+z[k]*p[2]
        pc[k]+=dot(los[k],shift)+np.interp(nadir[k],np.arange(len(p)-3),p[3:])
    # Wu et al.: dipolos efetivos, ciclos ainda no intervalo principal.
    u=-los
    ds=x-u*dot(u,x)[:,None]-np.cross(u,y)
    dr=ENU[1]-u*dot(u,ENU[1])[:,None]+np.cross(u,-ENU[0])
    wind=np.arctan2(dot(u,np.cross(ds,dr)),dot(ds,dr))/(2*np.pi)
    return pc,wind

def mapping(s):
    # Niell, faixa de latitude absoluta <= 15 graus.
    def cf(a,b,c):
        return (1+a/(1+b/(1+c)))/(s+a/(s+b/(s+c)))
    dry=cf(.0012769934,.0029153695,.062610505)+.02175*(1/s-cf(2.53e-5,5.49e-3,.00114))
    return dry,cf(.00058021897,.0014275268,.043472961)

def prepare(obs):
    day,t,o=m.observations(obs)
    # Preserva indicadores de perda de fase também nas épocas intermediárias.
    flags=np.nan_to_num(o[:,:,4])
    flags[1:]=np.maximum(flags[1:],flags[:-1]*(np.diff(t)[:,None]<30))
    sel=t%30==0
    t,o,flags=t[sel],o[sel],flags[sel]
    health,_=m.navigation(obs.with_suffix('.11n'),day,t)
    i,j=np.where(health & np.isfinite(o[:,:,:4]).all(axis=2))
    xyz,clk=m.satellite(m.products(ROOT.parent/'sp3',day),j,t[i],o[i,j,0],set())
    sat=m.rotate(xyz,-m.OMEGA*m.NORM(xyz-XYZ)/m.C)
    los=unit(sat-XYZ)
    s=dot(los,ENU[2])
    keep=(s>=np.sin(np.radians(10)))&np.isfinite(clk)
    i,j,sat,los,s,clk=[a[keep] for a in (i,j,sat,los,s,clk)]
    cal=antex(day)
    pc,wind=antennas(day,t[i],j,sat,los,np.arcsin(s),cal)
    md,mw=mapping(s)
    base=m.NORM(sat-XYZ)-m.C*clk+pc+(md-mw)*DRY
    # Ensaio de controle sem maré sólida
    c1,p2,l1,l2=o[i,j,:4].T
    code=A*c1+B*p2-base
    phase=A*L1*l1+B*L2*l2-base
    gf=L1*l1-L2*l2
    data=np.column_stack((j,s,mw,code,phase,gf,flags[i,j],wind))
    bounds=np.searchsorted(i,np.arange(len(t)+1))
    return day,t,data,bounds

class Kalman:
    """ZTD + 32 ambiguidades reais IF em m. Eliminação do relógio por diferenças."""
    def __init__(self):
        self.x=np.zeros(33)
        self.x[0]=2.55
        self.P=np.eye(33)*100
        self.P[0,0]=.30**2
        self.last=np.full(32,-1e8)
        self.gf=np.zeros(32)
        self.wind=np.zeros(32)
        self.previous=None
        self.begin=None
        self.count=0

    def step(self,t,rows):
        if len(rows)<5: return None
        j,s,mw,code,phase,gf,lli,wind=rows.T
        j=j.astype(int)
        # Controle por código após remoção robusta do relógio comum.
        v=code-mw*self.x[0]
        use=abs(v-np.median(v))<15
        if use.sum()<5: return None
        j,s,mw,code,phase,gf,lli,wind=[a[use] for a in (j,s,mw,code,phase,gf,lli,wind)]
        if self.previous is not None and t-self.previous>900:
            self.__init__()
        if self.begin is None: self.begin=t
        dt=0 if self.previous is None else t-self.previous
        self.P[0,0]+=(.006**2)*dt/3600
        self.previous=t
        gap=t-self.last[j]
        new=(gap>60)|(lli>0)|(abs(gf-self.gf[j])>.10)
        wind+=np.where(new,0,np.rint(self.wind[j]-wind))
        phase-=wind*(A*L1+B*L2)
        self.wind[j],self.gf[j],self.last[j]=wind,gf,t
        n=len(j)
        inn=phase-mw*self.x[0]-self.x[j+1]
        if (~new).sum()>=4:
            new |= abs(inn-np.median(inn[~new]))>1.5
        reset=j[new]+1
        self.reset=reset
        self.x[reset]=phase[new]-code[new]
        self.P[reset,:]=0
        self.P[:,reset]=0
        self.P[reset,reset]=1e4
        self.count+=len(reset)
        self.pred=(self.x.copy(),self.P.copy())
        # Diferenças entre observações da mesma época, com covariância completa.
        # A combinação do código e da fase compartilha o erro de relógio SP3.
        H=np.zeros((2*n,33))
        H[:,0]=np.tile(mw,2)
        H[n+np.arange(n),j+1]=1
        v=np.r_[code,phase]-H@self.x
        vari=np.r_[.9**2*(1+1/s),.012**2*(1+1/s**2)]
        R=np.diag(vari)+np.tile(np.eye(n)*.045**2,(2,2))
        pivot=n+np.argmax(s)
        sel=np.arange(2*n)!=pivot
        H=(H-H[pivot])[sel]
        v=(v-v[pivot])[sel]
        R=(R-R[pivot,:]-R[:,pivot,None]+R[pivot,pivot])[sel][:,sel]
        PH=self.P@H.T
        K=np.linalg.solve(H@PH+R,PH.T).T
        self.x+=K@v
        # Forma de Joseph para preservar positividade.
        M=np.eye(33)-K@H
        self.P=M@self.P@M.T+K@R@K.T
        self.P=(self.P+self.P.T)*.5
        return [int(t),self.x[0],np.sqrt(self.P[0,0]),n,t-self.begin,len(reset)]

def smooth(history):
    """Rauch–Tung–Striebel. Sem propagação entre ambiguidades de arcos distintos."""
    result=[]
    for a in range(len(history)-1,-1,-1):
        row,x,P,_,_=history[a]
        if a==len(history)-1 or history[a+1][0][4]==0:
            xs,Ps=x,P
        else:
            _,_,_,(xp,Pp),reset=history[a+1]
            cross=P.copy()
            cross[:,reset]=0.
            J=np.linalg.solve(Pp,cross.T).T
            xs=x+J@(xs-xp)
            Ps=P+J@(Ps-Pp)@J.T
            Ps=(Ps+Ps.T)*.5
        result.append([row[0],xs[0],np.sqrt(max(0.,Ps[0,0])),*row[3:]])
    return result[::-1]

def run(obs):
    day,t,data,b=prepare(obs)
    k=Kalman()
    history=[]
    for a,sec in enumerate(t):
        row=k.step(sec,data[b[a]:b[a+1]])
        if row is not None:
            history.append((row,k.x.copy(),k.P.copy(),k.pred,k.reset))
    for sub,rows in [('proprio',[h[0] for h in history]),('suavizado',smooth(history))]:
        dest=ROOT/'sem_mares'/'resultados'/sub
        dest.mkdir(parents=True,exist_ok=True)
        with (dest/f'{day}.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['segundos_GPST','ZTD_m','sigma_m','n_sat','arco_s','reinicios'])
            w.writerows(rows)
    print(day,'OK',flush=True)

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        list(pool.map(run,sorted((ROOT.parent/'obs/euzebio').glob('ceeu???1.11o'))))
