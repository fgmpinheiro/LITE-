"""Estimativa independente de ZTD pelo rnx2rtkp em PPP com posição fixa."""
from pathlib import Path
from datetime import date, timedelta
import subprocess, tempfile, csv, os, shutil
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
D=ROOT.parent
OBS=D/'obs/euzebio'
SP3=D/'sp3'
REF=[4985392.763,-3954993.281,-428437.967]
RTK=os.getenv('RNX2RTKP') or shutil.which('rnx2rtkp') or str(D/'GNSS_Posicao_CEEU/bin/rnx2rtkp')

def run(obs):
    day=date(2011,1,1)+timedelta(days=int(obs.name[4:7])-1)
    start=(day-date(1980,1,6)).days
    files=[obs,obs.with_suffix('.11n')]
    for d in (start-1,start,start+1):
        sp3=SP3/f'emr{d//7:04d}{d%7}.sp3'
        if sp3.exists() or d==start:
            files.append(sp3)
    dest=ROOT/'resultados/rtklib'
    dest.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        pos=Path(tmp)/'r.pos'
        cmd=[RTK,'-k','ppp.conf','-p','8','-r',*map(str,REF),'-ti','30','-y','1','-o',pos,*files]
        result=subprocess.run(cmd,cwd=ROOT,capture_output=True)
        if result.returncode or not pos.exists():
            raise RuntimeError(str(day)+str(result.stderr[-400:]))
        lines=pos.read_text().splitlines()
        head='\n'.join(x for x in lines if x.startswith('%'))
        if not all(x in head for x in ('PPP Fixed','Estimate ZTD','Precise')):
            raise RuntimeError(head)
        (dest/f'{day}.log').write_text(head+'\n')
        counts={}
        for line in lines:
            if not line or line.startswith('%'): continue
            a=line.split()
            if a[5]!='6': continue
            h,m,s=map(float,a[1].split(':'))
            seconds=(date.fromisoformat(a[0].replace('/','-'))-day).days*86400+h*3600+m*60+s
            counts[round(seconds)]=int(a[6])
        rows={}
        for line in Path(str(pos)+'.stat').read_text().splitlines():
            if not line.startswith('$TROP,'): continue
            _,week,sec,q,rec,z,sigma,*_=line.split(',')
            t=(int(week)*7-start)*86400+float(sec)
            i=round(t)
            if q=='6' and rec=='1' and abs(t-i)<=.05 and i in counts and 0<=i<86400:
                rows[i]=[i,z,sigma,counts[i]]
        if not rows: raise ValueError(f'Sem ZTD PPP em {day}')
        with (dest/f'{day}.csv').open('w',newline='') as out:
            w=csv.writer(out)
            w.writerow(['segundos_GPST','ZTD_m','sigma_m','n_sat'])
            w.writerows(rows.values())
        print(day,len(rows),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(run,sorted(OBS.glob('ceeu???1.11o'))))
