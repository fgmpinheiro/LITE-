"""Integração dos três métodos na grade de 5 min GPST. Nenhuma interpolação GNSS."""
from datetime import datetime,timedelta
from pathlib import Path
import csv, json, itertools, argparse, webbrowser
import numpy as np
import iwv

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'resultados'
METHODS=('LITE','GipsyX','RTKLIB','LITE_RTS')

def load(sub):
    series={}
    for file in sorted((OUT/sub).glob('????-??-??.csv')):
        midnight=datetime.fromisoformat(file.stem)
        start=last=None
        with file.open() as f:
            for row in csv.DictReader(f):
                sec=int(row['segundos_GPST'])
                t=midnight+timedelta(seconds=sec)
                if last is None or sec-last>900: start=sec
                last=sec
                if sec%300: continue
                if t in series: raise ValueError(f'Duplicata {sub}: {t}')
                series[t]=(float(row['ZTD_m']),float(row['sigma_m']),sec-start,int(row['n_sat']))
    if not series: raise ValueError('Série ausente: '+sub)
    return series

def compute(metfile):
    at=iwv.meteo(metfile)
    dry=iwv.dry_value(ROOT/'entrada')
    gipsy={t:(dry+w,s) for t,(w,s) in iwv.read_tdp(ROOT/'entrada',None)}
    lite,rtk=load('proprio'),load('rtklib')
    rts=load('suavizado')
    if rts.keys()!=lite.keys(): raise ValueError('Séries causal e suavizada incompatíveis')
    rows=[]
    for t in sorted(lite.keys()|rtk.keys()|gipsy.keys()):
        utc=t-iwv.GPS_UTC
        temp,p=at(utc)
        tm=70.2+.72*(temp+273.15)
        k=iwv.factor(tm)
        h=iwv.zhd(p)
        row=dict(GPST=t.isoformat(),UTC=utc.isoformat(),pressao_hPa=p,Ts_C=temp,Tm_K=tm,ZHD_m=h)
        common=t in lite and t in gipsy and t in rtk
        row['comum']=int(common)
        row['apos_60min']=int(common and min(lite[t][2],rtk[t][2])>=3600)
        for name,series in zip(METHODS,[lite,gipsy,rtk,rts]):
            v=series.get(t)
            row['ZTD_'+name+'_m']=v[0] if v else None
            row['sigma_ZTD_'+name+'_m']=v[1] if v else None
            row['ZWD_'+name+'_m']=v[0]-h if v else None
            row['IWV_'+name+'_kg_m2']=k*(v[0]-h) if v else None
            if name!='GipsyX':
                row['n_'+name]=v[3] if v else None
                row['minutos_'+name]=v[2]/60 if v else None
        row['alerta_ZWD']=int(any(row['ZWD_'+x+'_m'] is not None and row['ZWD_'+x+'_m']<=0 for x in METHODS))
        rows.append(row)
    return rows

def statistics(rows):
    metrics=[]
    for date in ['periodo']+sorted({r['GPST'][:10] for r in rows}):
        for choice in ('comum','apos_60min'):
            selected=[r for r in rows if r[choice] and (date=='periodo' or r['GPST'].startswith(date))]
            if not selected: continue
            for var,unit,scale in [('ZTD','m',1000),('IWV','kg_m2',1)]:
                a=np.array([[r[f'{var}_{m}_{unit}'] for m in METHODS] for r in selected])*scale
                for i,j in [(0,1),(2,1),(0,2),(3,1),(3,2)]:
                    d=a[:,i]-a[:,j]
                    metrics.append(dict(data=date,amostra=choice,variavel=var,unidade='mm' if scale==1000 else unit,
                        A=METHODS[i],B=METHODS[j],n=len(d),media_A=a[:,i].mean(),media_B=a[:,j].mean(),
                        vies_A_menos_B=d.mean(),MAE=np.mean(abs(d)),RMSE=np.sqrt(np.mean(d*d)),
                        p95_abs=np.percentile(abs(d),95),correlacao=np.corrcoef(a[:,i],a[:,j])[0,1] if len(d)>1 else None))
    return metrics

def report(rows,metrics,metfile):
    iwv.write_csv(OUT/'serie.csv',rows)
    iwv.write_csv(OUT/'metricas.csv',metrics)
    points=[[r['GPST'],r['comum'],r['apos_60min']]+[round(r[key],6) if r[key] is not None else None
        for key in ['IWV_'+m+'_kg_m2' for m in METHODS]+['ZTD_'+m+'_m' for m in METHODS]] for r in rows]
    html=(ROOT/'painel.html').read_text().replace('/*PONTOS*/[]',json.dumps(points,allow_nan=False,separators=(',',':')))
    html=html.replace('FONTE_MET','ERA5 via Open-Meteo' if metfile==ROOT/'era5.json' else 'Meteorologia externa')
    (OUT/'comparacao.html').write_text(html)
    for m in metrics[:20]:
        print(m['amostra'],m['n'],m['variavel'],m['A'],m['B'],*[round(m[k],4) for k in ['media_A','media_B','vies_A_menos_B','RMSE','correlacao']])

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--meteo',type=Path,default=ROOT/'era5.json')
    parser.add_argument('--sem-abrir',action='store_true')
    args=parser.parse_args()
    rows=compute(args.meteo)
    report(rows,statistics(rows),args.meteo)
    if not args.sem_abrir:
        webbrowser.open((OUT/'comparacao.html').as_uri())
