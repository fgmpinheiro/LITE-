#!/usr/bin/env python3
"""IWV de Eusébio (CEEU), abril de 2011. Apenas biblioteca padrão do Python."""
from pathlib import Path
from datetime import datetime, timedelta
from bisect import bisect_left
from math import cos, radians
from statistics import mean
import json, csv, argparse, webbrowser, re

ROOT = Path(__file__).resolve().parent
ORIGIN = datetime(2000,1,1,12)
# Em abril de 2011 GPS-UTC = 15 s. Não usar esta constante em outros períodos.
GPS_UTC = timedelta(seconds=15)
LAT = -3.87754880
HEIGHT_KM = 0.02175
RV, K2P, K3 = 461.522, 22.1, 373900.0

def zhd(pressure):
    """Saastamoinen / Davis. Pressão da estação em hPa, retorno em metros."""
    return 0.0022768*pressure/(1-0.00266*cos(2*radians(LAT))-0.00028*HEIGHT_KM)

def factor(tm):
    """kg m^-2 por metro de ZWD. Constantes de refratividade por hPa."""
    return 1e8/(RV*(K2P+K3/tm))

def calculate(wet, sigma, dry, pressure, temp, tm=None):
    if tm is None:
        tm = 70.2+0.72*(temp+273.15)
    if not (200<tm<330 and 850<pressure<1100 and -50<temp<60 and
            0<wet<1 and 0<=sigma<1 and 2<dry<2.6):
        raise ValueError('Entrada fora da faixa esperada para CEEU. Confira as unidades.')
    hydro = zhd(pressure)
    total = dry+wet
    corrected = total-hydro
    if corrected <= 0:
        raise ValueError('ZWD não positivo. Verifique o ZTD e a pressão.')
    k = factor(tm)
    return dict(temperatura_C=temp,pressao_hPa=pressure,Tm_K=tm,WetZ_m=wet,
                DryZ_m=dry,ZTD_m=total,ZHD_m=hydro,ZWD_m=corrected,
                fator_kg_m3=k,IWV_direto_kg_m2=k*wet,IWV_kg_m2=k*corrected,
                sigma_parcial_kg_m2=k*sigma)

def meteo(file):
    if file.suffix.lower()=='.json':
        data=json.loads(file.read_text())
        if data['utc_offset_seconds']!=0 or data['hourly_units']['surface_pressure']!='hPa' or data['hourly_units']['temperature_2m']!='°C':
            raise ValueError('ERA5: esperados UTC, °C e hPa')
        h=data['hourly']
        table=list(zip(h['time'],h['temperature_2m'],h['surface_pressure'],strict=True))
    else:
        with file.open(encoding='utf-8-sig') as f:
            table=[(r['utc'],r['temperatura_C'],r['pressao_hPa']) for r in csv.DictReader(f)]
    samples=sorted((datetime.fromisoformat(t),float(tc),float(p)) for t,tc,p in table if tc is not None and p is not None)
    times=[a[0] for a in samples]
    if not times or len(set(times))!=len(times) or any(t.tzinfo for t in times):
        raise ValueError('Forneça horários UTC únicos, sem sufixo de fuso.')
    def at(t):
        i=bisect_left(times,t)
        if i<len(times) and times[i]==t:
            return samples[i][1:]
        if not 0<i<len(times) or times[i]-times[i-1]>timedelta(hours=1):
            raise ValueError(f'Sem meteorologia a até uma hora de {t} UTC.')
        f=(t-times[i-1])/(times[i]-times[i-1])
        return tuple((1-f)*a+f*b for a,b in zip(samples[i-1][1:],samples[i][1:]))
    return at

def read_tdp(folder,dia):
    records={}
    for file in sorted(folder.glob('ceeu???1_smoothFinal.tdp')):
        if dia and int(file.name[4:7])!=dia:
            continue
        with file.open() as f:
            for line in f:
                if not line.rstrip().endswith('.Station.CEEU.Trop.WetZ'):
                    continue
                seconds,prior,estimate,sigma,tag=line.split()
                t=ORIGIN+timedelta(seconds=float(seconds))
                if (t.year,t.month)!=(2011,4) or t.strftime('%j')!=file.name[4:7]:
                    raise ValueError('Data incompatível: '+file.name)
                if t in records:
                    raise ValueError('Época repetida: '+str(t))
                records[t]=(float(estimate),float(sigma))
    if not records:
        raise ValueError('Sem registros WetZ de CEEU para a seleção.')
    return sorted(records.items())

def dry_value(folder):
    tree=(folder/'debug.tree').read_text()
    values=re.findall(r'^\s*DryZ\s+(\S+)\s+#\s+\.Station\.CEEU\.Trop\.DryZ\b',tree,re.M)
    if len(values)!=1:
        raise ValueError('Indique o atraso hidrostático original em metros com --dry.')
    return float(values[0])

def write_csv(file,rows):
    with file.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        for r in rows:
            writer.writerow({k:round(v,8) if isinstance(v,float) else v for k,v in r.items()})

def run(args):
    dry=args.dry if args.dry is not None else dry_value(args.tdp)
    met=meteo(args.meteo)
    rows=[]
    byday={}
    for t,(wet,sigma) in read_tdp(args.tdp,args.dia):
        utc=t-GPS_UTC
        temp,p=met(utc)
        values=calculate(wet,sigma,dry,p,temp,args.tm)
        row=dict(GPST=t.isoformat(),UTC=utc.isoformat(),**values)
        rows.append(row)
        byday.setdefault(str(t.date()),[]).append(row)
    daily=[]
    for date,items in byday.items():
        vals=[r['IWV_kg_m2'] for r in items]
        daily.append(dict(data_GPST=date,epocas=len(vals),cobertura_pct=100*len(vals)/288,
                          media_kg_m2=mean(vals),min_kg_m2=min(vals),max_kg_m2=max(vals)))
    output=args.saida
    output.mkdir(exist_ok=True,parents=True)
    name='IWV_CEEU'+(f'_{args.dia:03}' if args.dia else '')
    write_csv(output/(name+'.csv'),rows)
    write_csv(output/(name+'_diario.csv'),daily)
    points=[[r['GPST'],*[round(r[k],5) for k in ('IWV_kg_m2','IWV_direto_kg_m2',
             'temperatura_C','pressao_hPa','Tm_K','ZWD_m','sigma_parcial_kg_m2')]] for r in rows]
    model=('ERA5 via Open-Meteo' if args.meteo==ROOT/'era5.json' else 'Meteorologia externa')
    model+=f' · DryZ adotado {dry:.6f} m · '+('Tm de Bevis' if args.tm is None else f'Tm fixo {args.tm:g} K')
    page=(ROOT/'painel.html').read_text().replace('/*SERIE*/[]',json.dumps(points,separators=(',',':')))
    report=output/(name+'.html')
    report.write_text(page.replace('ARQUIVO_IWV',name).replace('MODELO_IWV',model))
    vals=[r['IWV_kg_m2'] for r in rows]
    print(len(rows),'épocas em',len(daily),'dias. Mínimo, média e máximo (kg/m²):',min(vals),mean(vals),max(vals))
    print('Média direta:',mean(r['IWV_direto_kg_m2'] for r in rows))
    print(report)
    if not args.sem_abrir:
        webbrowser.open(report.as_uri())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    source=ROOT.parent/'iwv2023/proc_Gipsyx/euzebio'
    p.add_argument('--tdp',type=Path,default=source if source.is_dir() else ROOT/'entrada')
    p.add_argument('--meteo',type=Path,default=ROOT/'era5.json',help='CSV UTC ou JSON Open-Meteo')
    p.add_argument('--tm',type=float,help='Tm fixa em kelvin para teste de sensibilidade')
    p.add_argument('--dry',type=float,help='DryZ original do GipsyX em metros')
    p.add_argument('--dia',type=int,choices=range(93,118))
    p.add_argument('--saida',type=Path,default=ROOT/'resultados')
    p.add_argument('--sem-abrir',action='store_true')
    run(p.parse_args())
