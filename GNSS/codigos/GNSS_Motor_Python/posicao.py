#!/usr/bin/env python3
"""Calcula a série CEEU sem RTKLIB e gera CSV e gráfico offline."""
import argparse
import csv
import json
import webbrowser
from pathlib import Path

import numpy as np
from motor import process, geographic, frame, C, NORM

ROOT = Path(__file__).resolve().parent
REF = np.array([[4985392.763, -3954993.281, -428437.967]])
AXES = frame(*geographic(REF)[:2])[0]
MODELS = ['ionosfera','troposfera','sagnac','relatividade','relogio']


def hhmmss(t):
    h,rest = divmod(round(t*1000),3600000)
    m,ms = divmod(rest,60000)
    return f'{h:02}:{m:02}:{ms/1000:06.3f}'


def export(obs,args,out):
    day,t,state,dop,ok,res = process(obs,args.sp3,args.mascara,args.sem)
    name = day.isoformat()
    # O filtro independe da referência IBGE. Guardar candidatos rejeitados.
    raw = ok.copy()
    rms_all = np.sqrt(np.nansum(res**2,axis=1)/np.maximum(1,np.isfinite(res).sum(axis=1)))
    if args.limite:
        ok &= rms_all <= args.limite
    with (out/'residuos'/(name+'_rejeitadas.csv')).open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['hora_GPST','X_m','Y_m','Z_m','rms_residuos_m'])
        for i in np.flatnonzero(raw & ~ok):
            w.writerow([hhmmss(t[i]),*state[i,:3],rms_all[i]])
    if not ok.any():
        raise ValueError(f'{name}: nenhuma solução válida, verifique as opções.')
    x = state[ok,:3]
    lat,lon,h = geographic(x)
    east,north,up = ((x-REF)@AXES.T).T
    horiz = np.hypot(east,north)
    used = np.isfinite(res).sum(axis=1)
    rms = np.sqrt(np.nanmean(res[ok]**2,axis=1))
    cols = ['data','hora_GPST','latitude_graus','longitude_graus','altura_elipsoidal_m',
            'norte_m','leste_m','horizontal_m','satelites','X_m','Y_m','Z_m',
            'vertical_m','relogio_receptor_ns','HDOP','VDOP','PDOP','TDOP','GDOP','rms_residuos_m']
    with (out/(name+'.csv')).open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for k,i in enumerate(np.flatnonzero(ok)):
            w.writerow([name,hhmmss(t[i]),f'{np.degrees(lat[k]):.10f}',f'{np.degrees(lon[k]):.10f}',
                        *np.round([h[k],north[k],east[k],horiz[k]],5),used[i],
                        *np.round([*x[k],up[k],state[i,3]*1e9/C,*dop[i],rms[k]],5)])
    with (out/'residuos'/(name+'.csv')).open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(['hora_GPST','solucao_valida']+[f'G{i:02}_m' for i in range(1,33)])
        for i in range(len(t)):
            w.writerow([hhmmss(t[i]),int(ok[i])]+[f'{v:.4f}' if raw[i] and np.isfinite(v) else '' for v in res[i]])
    stats = [np.degrees(lat.mean()),np.degrees(lon.mean()),h.mean(),
             *[np.sqrt(np.mean(v*v)) for v in (north,east,horiz)]]
    print(name, f'{ok.sum()}/{len(t)} épocas, RMS horizontal {stats[-1]:.3f} m',flush=True)
    return dict(date=name,stats=stats,points=np.column_stack((t[ok],north,east)).round(4).tolist(),
                observed=len(t))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dia',type=int,help='Dia do ano (93 até 117 para abril de 2011)')
    cli.add_argument('--obs',type=Path,default=ROOT.parent/'obs/euzebio')
    cli.add_argument('--sp3',type=Path,default=ROOT.parent/'sp3')
    cli.add_argument('--sem',nargs='+',choices=MODELS,default=[],help='Desativar modelos para experimentos')
    cli.add_argument('--mascara',type=float,default=10,help='Elevação mínima em graus')
    cli.add_argument('--sem-abrir',action='store_true')
    cli.add_argument('--limite',type=float,help='Limite RMS de resíduos em m. Zero desativa.')
    args=cli.parse_args()
    default_limit=0 if args.sem else 10
    if args.limite is None:
        args.limite=default_limit
    if not np.isfinite(args.limite) or args.limite<0:
        cli.error('Limite inválido')
    if not 0<=args.mascara<90:
        cli.error('Máscara fora de [0,90)')
    paths=sorted(args.obs.glob('ceeu????.??o'))
    if args.dia is not None:
        paths=[p for p in paths if int(p.name[4:7])==args.dia]
    if not paths:
        cli.error('Nenhuma observação encontrada para a seleção')
    mode = 'completo' if not args.sem else 'sem_'+'_'.join(sorted(set(args.sem)))
    if args.mascara!=10:
        mode+=f'_mascara_{args.mascara:g}'
    if args.limite!=default_limit:
        mode+=f'_limite_{args.limite:g}'
    out=ROOT/'resultados'/mode
    (out/'residuos').mkdir(exist_ok=True,parents=True)
    days=[export(p,args,out) for p in paths]
    label='Todos os modelos' if not args.sem else 'Sem '+', '.join(args.sem)
    label+=f' • máscara {args.mascara:g}° • '+('C1 com TGD' if 'ionosfera' in args.sem else 'C1/P2')
    label+=f' • limite RMS residual {args.limite:g} m' if args.limite else ' • sem corte residual'
    template=(ROOT/'grafico.html').read_text()
    html=template.replace('/*DADOS*/[]',json.dumps(days,separators=(',',':'))).replace('MODELOS_GPS',label)
    report=out/('CEEU'+('_'+days[0]['date'] if args.dia is not None else '')+'.html')
    report.write_text(html)
    print(report)
    if not args.sem_abrir:
        webbrowser.open(report.as_uri())

if __name__=='__main__':
    main()
