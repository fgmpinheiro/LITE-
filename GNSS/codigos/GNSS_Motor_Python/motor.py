"""SPP GPS independente, RINEX 2 CEEU + SP3 EMR. Tempos GPST, distâncias SI."""
from datetime import date, timedelta
from collections import defaultdict
import numpy as np

C = 299792458.
OMEGA = 7.2921151467e-5
GAMMA = (1575.42 / 1227.60)**2
A, F = 6378137., 1/298.257222101
E2 = F * (2-F)
NORM = lambda a: np.linalg.norm(a, axis=-1)


def header(f):
    for line in f:
        if 'END OF HEADER' in line:
            return
        yield line
    raise ValueError("Cabeçalho RINEX incompleto")


def observations(path):
    """Cada linha devolvida corresponde a uma época, cada coluna a um GPS."""
    epochs, samples = [], []
    with path.open(encoding='latin1') as f:
        info = {l[60:].strip():l[:60] for l in header(f)}
        if info['MARKER NAME'].strip() != 'CEEU':
            raise ValueError('O relatório usa referência exclusiva da CEEU')
        day = date(*map(int, info['TIME OF FIRST OBS'].split()[:3]))
        if info['# / TYPES OF OBSERV'].split() != ['4','L1','C1','L2','P2']:
            raise ValueError('Esperado RINEX 2 CEEU com L1 C1 L2 P2')
        for line in f:
            if not line.strip():
                continue
            flag, n = int(line[28]), int(line[29:32])
            if flag in (2,3,4,5):
                for _ in range(n):
                    next(f)
                continue
            ids = line[32:68].rstrip()
            for _ in range((n-1)//12):
                ids += next(f)[32:68].rstrip()
            row = np.full((32,2),np.nan)
            for k in range(n):
                record = next(f)
                sat = ids[k*3:k*3+3]
                if sat.startswith('G') and flag in (0,1):
                    for col,offset in enumerate((16,48)):
                        value = record[offset:offset+14].strip()
                        if value and 1.5e7 < float(value) < 3.5e7:
                            row[int(sat[1:])-1,col] = float(value)
            if flag in (0,1):
                epochs.append(int(line[10:12])*3600+int(line[13:15])*60+float(line[15:26]))
                samples.append(row)
    return day, np.asarray(epochs), np.array(samples)


def navigation(path, day, times):
    """Estado de saúde e TGD da efeméride GPS mais próxima de cada época."""
    data = defaultdict(list)
    with path.open(encoding='latin1') as f:
        list(header(f))
        for first in f:
            if not first.strip():
                continue
            block = [next(f).replace('D','E') for _ in range(7)]
            prn,y,m,d,h,minute = map(int, first[:17].split())
            t = (date(2000+y,m,d)-day).days*86400+h*3600+minute*60+float(first[17:22])
            health,tgd = [float(block[5][i:i+19]) for i in (22,41)]
            data[prn-1].append((t,health,tgd))
    ok = np.zeros((len(times),32),bool)
    bias = np.zeros_like(ok,dtype=float)
    for j,records in data.items():
        r = np.array(sorted(records))
        delta = abs(times[:,None]-r[:,0])
        idx = delta.argmin(axis=1)
        ok[:,j] = (r[idx,1]==0) & (delta.min(axis=1)<=7500)
        bias[:,j] = r[idx,2]
    return ok,bias


def products(folder, day):
    """Carrega arquivos adjacentes para interpolação nas bordas do dia."""
    grid = {}
    for shift in (-1,0,1):
        target = day+timedelta(days=shift)
        week,dow = divmod((target-date(1980,1,6)).days,7)
        path = folder/f'emr{week:04d}{dow}.sp3'
        if shift and not path.exists():
            continue
        with path.open(encoding='latin1') as f:
            for line in f:
                if line.startswith('*'):
                    y,m,d,h,minute,s = map(float,line[1:].split()[:6])
                    t = (date(int(y),int(m),int(d))-day).days*86400+h*3600+minute*60+s
                    grid[t] = np.full((32,4),np.nan)
                elif line.startswith('PG'):
                    v = np.array([float(line[i:i+14]) for i in (4,18,32,46)])
                    if NORM(v[:3])>10000 and abs(v[3])<999999:
                        grid[t][int(line[2:4])-1] = v*[1000,1000,1000,1e-6]
    ts = np.array(sorted(grid))
    if len(ts)<11 or not np.allclose(np.diff(ts),900):
        raise ValueError('Esperado SP3 EMR com grade contínua de 900 s')
    return ts,np.stack([grid[t] for t in ts])


def rotate(r, angle):
    """Rotação ativa sobre o eixo Z."""
    x,y,z = np.moveaxis(r,-1,0)
    c,s = np.cos(angle),np.sin(angle)
    return np.stack((c*x-s*y,s*x+c*y,z),axis=-1)


def lagrange(u):
    # Pesos de Lagrange nos nós 0 a 10, inclusive se u coincidir com um nó.
    factors = u[:,None] - np.arange(11)
    left = np.ones_like(factors)
    right = left.copy()
    left[:,1:] = np.cumprod(factors[:,:-1],axis=1)
    right[:,:-1] = np.cumprod(factors[:,1:][:,::-1],axis=1)[:,::-1]
    return left*right / np.array([3628800,-362880,80640,-30240,17280,-14400,
                                   17280,-30240,80640,-362880,3628800])


def satellite(grid, prn, receive, code, off):
    ts,values = grid
    t0 = receive-code/C
    def clock(t):
        i = np.clip(np.searchsorted(ts,t)-1,0,len(ts)-2)
        u = np.clip((t-ts[i])/900,0,1)
        return (1-u)*values[i,prn,3]+u*values[i+1,prn,3]
    # O relógio SP3 determina a transmissão mesmo no teste sem correção de relógio.
    tx = t0-np.nan_to_num(clock(t0))
    first = np.clip(np.searchsorted(ts,tx)-6,0,len(ts)-11)
    ix = first[:,None]+np.arange(11)
    nodes = rotate(values[ix,prn[:,None],:3], OMEGA*(ts[ix]-tx[:,None]))
    u = (tx-ts[first])/900
    def position(q):
        return np.einsum('ij,ijk->ik',lagrange(q),nodes)
    xyz = position(u)
    # Derivada central em referencial comum. r·(omega x r) é nulo.
    vel = position(u+0.5/900)-position(u-0.5/900)
    rel = -2*np.sum(xyz*vel,axis=1)/C**2
    dt = clock(tx)
    if 'relatividade' not in off:
        dt += rel
    if 'relogio' in off:
        dt = np.zeros_like(dt)
    return xyz,dt


def geographic(xyz):
    x,y,z = xyz.T
    r = np.hypot(x,y)
    phi = np.arctan2(z,r*(1-E2))
    for _ in range(6):
        nu = A/np.sqrt(1-E2*np.sin(phi)**2)
        phi = np.arctan2(z+nu*E2*np.sin(phi),r)
    return phi,np.arctan2(y,x),r/np.cos(phi)-nu


def frame(phi,lam):
    s,c = np.sin(phi),np.cos(phi)
    y,x = np.sin(lam),np.cos(lam)
    return np.stack([np.stack(v,axis=1) for v in
        ((-y,x,np.zeros_like(s)),(-s*x,-s*y,c),(c*x,c*y,s))],axis=1)


def saastamoinen(phi,h,sinel):
    h = np.clip(h,0,10000)
    temp = 15-0.0065*h+273.16
    pressure = 1013.25*(1-2.2557e-5*h)**5.2568
    vapour = 6.108*.7*np.exp((17.15*temp-4684)/(temp-38.45))
    dry = 0.0022768*pressure/(1-.00266*np.cos(2*phi)-.00028*h/1000)
    wet = .002277*(1255/temp+.05)*vapour
    return (dry+wet)[:,None]/np.maximum(sinel,.05)


def estimate(sat, measured, mask, off):
    """WLS vetorizado por época, sem reutilização da posição da época anterior."""
    good = np.isfinite(measured) & np.isfinite(sat).all(axis=2)
    sat = np.nan_to_num(sat)
    measured = np.nan_to_num(measured)
    state = np.zeros((len(sat),4))
    for step in range(12):
        xyz = state[:,:3]
        rotated = sat
        if 'sagnac' not in off:
            rotated = rotate(sat,-OMEGA*NORM(sat-xyz[:,None,:])/C)
        diff = rotated-xyz[:,None,:]
        rho = np.maximum(1.,NORM(diff))
        los = diff/rho[:,:,None]
        active = good.copy()
        weight = active.astype(float)
        trop = 0.
        if step>=5:
            phi,lam,h = geographic(xyz)
            axes = frame(phi,lam)
            sinel = np.einsum('ijk,ik->ij',los,axes[:,2])
            active &= sinel>=np.sin(np.radians(mask))
            if 'troposfera' not in off:
                trop = saastamoinen(phi,h,sinel)
            # Variância código IF + órbita/relógio + atraso troposférico.
            se = np.maximum(sinel,.05)
            weight = active/(.81*(1+1/se)+.01+(.3/(se+.1))**2)
        design = np.concatenate((-los,np.ones_like(rho[:,:,None])),axis=2)
        residual = measured-rho-state[:,3,None]-trop
        trans = design.transpose(0,2,1)*weight[:,None,:]
        normal = trans@design
        valid = (active.sum(axis=1)>=4) & (np.linalg.det(normal)>1e-10)
        normal[~valid] = np.eye(4)
        correction = np.linalg.solve(normal,trans@residual[:,:,None])[:,:,0]
        correction[~valid]=0
        state += correction
        if step>=7 and np.all(NORM(correction)<1e-5):
            break
    gram = design.transpose(0,2,1)@(active[:,:,None]*design)
    gram[~valid] = np.eye(4)
    q = np.linalg.inv(gram)
    local = axes@q[:,:3,:3]@axes.transpose(0,2,1)
    hd,vd = local[:,0,0]+local[:,1,1],local[:,2,2]
    dop = np.sqrt(np.maximum(0,np.stack([hd,vd,hd+vd,q[:,3,3],hd+vd+q[:,3,3]],axis=1)))
    valid &= (NORM(correction)<1e-4) & (dop[:,4]<30)
    valid &= (NORM(state[:,:3])>6e6)&(NORM(state[:,:3])<7e6)
    return state,dop,valid,np.where(active,residual,np.nan)


def process(path,sp3,mask,off):
    day,t,obs = observations(path)
    healthy,tgd = navigation(path.with_suffix(path.suffix[:-1]+'n'),day,t)
    c1,p2 = obs[:,:,0],obs[:,:,1]
    code = c1-C*tgd if 'ionosfera' in off else (GAMMA*c1-p2)/(GAMMA-1)
    i,j = np.where(healthy & np.isfinite(code))
    xyz,clk = satellite(products(sp3,day),j,t[i],c1[i,j],off)
    sat = np.full((len(t),32,3),np.nan)
    sat[i,j] = xyz
    corrected = np.full_like(code,np.nan)
    corrected[i,j] = code[i,j]+C*clk
    state,dop,valid,res = estimate(sat,corrected,mask,off)
    return day,t,state,dop,valid,res
