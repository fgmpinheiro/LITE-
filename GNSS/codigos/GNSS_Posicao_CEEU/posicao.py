#!/usr/bin/env python3
"""Posicionamento pontual GPS da CEEU, em tempo GPS. Python 3.10+."""
import argparse, csv, datetime as dt, json, os, shutil, subprocess, tempfile, webbrowser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from math import atan2, sin, cos, degrees, sqrt, hypot
from statistics import mean

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'resultados'
REF = (4985392.763, -3954993.281, -428437.967)  # IBGE CEEU, SIRGAS2000
A = 6378137.0
F = 1 / 298.257222101  # GRS80
E2 = F*(2-F)

def geod(x,y,z):
    p = hypot(x,y)
    lat = atan2(z,p*(1-E2))
    for _ in range(6):
        n = A/sqrt(1-E2*sin(lat)**2)
        lat = atan2(z+E2*n*sin(lat),p)
    return lat, atan2(y,x), p/cos(lat)-n

phi, lam, h0 = geod(*REF)

def errors(x,y,z):
    dx,dy,dz = (a-b for a,b in zip((x,y,z),REF))
    east = -sin(lam)*dx + cos(lam)*dy
    north = -sin(phi)*(cos(lam)*dx+sin(lam)*dy)+cos(phi)*dz
    return north,east

def rms(v):
    return sqrt(mean(x*x for x in v))

def orbit(day):
    week,dow = divmod((day-dt.date(1980,1,6)).days,7)
    return args.sp3 / f'emr{week:04d}{dow}.sp3'

def solve(obs):
    with obs.open(encoding='latin1') as f:
        for line in f:
            if 'MARKER NAME' in line and line[:60].strip()!='CEEU':
                raise ValueError('Estação diferente de CEEU')
            if 'TIME OF FIRST OBS' in line:
                day = dt.date(*map(int,line.split()[:3]))
                break
        else:
            raise ValueError('Data ausente no RINEX')
    date = day.isoformat()
    nav = obs.with_suffix(obs.suffix[:-1]+'n')
    if not nav.exists() or not orbit(day).exists():
        raise FileNotFoundError(f'Confira {nav} e {orbit(day)}')
    orbits = [orbit(day+dt.timedelta(days=i)) for i in (-1,0,1)]
    files = [obs,nav]+[x for x in orbits if x.is_file()]
    with tempfile.TemporaryDirectory() as tmp:
        pos = Path(tmp)/'sol.pos'
        cmd = [engine,'-k',ROOT/'sp3.conf','-o',pos,*files]
        proc = subprocess.run(cmd,capture_output=True)
        if proc.returncode or not pos.exists():
            raise RuntimeError(proc.stderr[-400:].decode(errors='replace'))
        lines = pos.read_text(errors='replace').splitlines()
    rows, plot = [], []
    for line in lines:
        if not line.strip() or line.startswith('%'):
            continue
        d,t,x,y,z,q,ns,*_ = line.split()
        if q != '5' or d.replace('/','-') != date:
            continue
        xyz = tuple(map(float,(x,y,z)))
        lat,lon,h = geod(*xyz)
        n,e = errors(*xyz)
        sec = sum(float(v)*u for v,u in zip(t.split(':'),(3600,60,1)))
        rows.append([date,t,round(degrees(lat),9),round(degrees(lon),9),round(h,4),
                     round(n,4),round(e,4),round(hypot(n,e),4),int(ns),*xyz])
        plot.append([sec,round(n,3),round(e,3)])
    if not rows:
        raise ValueError(f'{obs.name}: nenhuma solução GPS válida')
    with (OUT/(date+'.csv')).open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow('data hora_GPST latitude_graus longitude_graus altura_elipsoidal_m norte_m leste_m horizontal_m satelites X_m Y_m Z_m'.split())
        writer.writerows(rows)
    stats = [mean(r[i] for r in rows) for i in (2,3,4)]+[rms(r[i] for r in rows) for i in (5,6,7)]
    print(date,len(rows),'soluções | RMS horizontal %.2f m'%stats[-1],flush=True)
    return dict(date=date,stats=stats,points=plot)

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--obs',type=Path,default=ROOT.parent/'obs/euzebio')
    parser.add_argument('--sp3',type=Path,default=ROOT.parent/'sp3')
    parser.add_argument('--dia',help='Dia do ano, por exemplo 093. Omita para todos.')
    parser.add_argument('--sem-abrir',action='store_true')
    args=parser.parse_args()
    engine=ROOT/'bin/rnx2rtkp'
    if not os.access(engine,os.X_OK):
        engine=shutil.which('rnx2rtkp')
        if not engine:
            parser.error('Instale RTKLIB ou restaure a permissão de execução de bin/rnx2rtkp.')
    OUT.mkdir(exist_ok=True)
    obs=sorted(args.obs.glob('ceeu????.??o'))
    if args.dia:
        obs=[f for f in obs if f.name[4:7]==args.dia.zfill(3)]
    if not obs:
        parser.error('Não encontrei observações CEEU para a seleção.')
    with ThreadPoolExecutor(max_workers=5) as pool:
        days=list(pool.map(solve,obs))
    report=OUT/('CEEU'+('_'+days[0]['date'] if args.dia else '')+'.html')
    template=(ROOT/'grafico.html').read_text()
    report.write_text(template.replace('/*DADOS*/[]',json.dumps(days,separators=(',',':'))))
    print(report)
    if not args.sem_abrir:
        webbrowser.open(report.as_uri())
