"""Validação opcional usando somente os CSV já disponíveis da solução anterior."""
import csv
from pathlib import Path
import numpy as np
from posicao import ROOT

def load(folder):
    data = {}
    for f in sorted(folder.glob('????-??-??.csv')):
        with f.open() as stream:
            for row in csv.DictReader(stream):
                hora = row['hora_GPST']
                if int(hora.split('.')[1])>10:
                    raise ValueError('Horário fora da tolerância de 10 ms: '+hora)
                key = row['data']+' '+hora.split('.')[0]
                if key in data:
                    raise ValueError('Época duplicada: '+key)
                data[key]=[float(row[k]) for k in ('norte_m','leste_m','altura_elipsoidal_m')]
    return data

def compare():
    new = load(ROOT/'resultados/completo')
    old = load(ROOT.parent/'GNSS_Posicao_CEEU/resultados')
    common = sorted(new.keys() & old.keys())
    if not common:
        raise ValueError('Sem épocas em comum. Processe os dois conjuntos antes de comparar.')
    a,b = [np.array([data[k] for k in common]) for data in (new,old)]
    print('Python, RTKLIB, comuns:',len(new),len(old),len(common))
    for label,arr in [('Python',a),('RTKLIB',b),('Diferença',a-b)]:
        h=np.hypot(arr[:,0],arr[:,1])
        print(label,'RMS N/E/H',*np.sqrt(np.mean(np.column_stack((arr[:,:2],h))**2,0)),
              'P50/P95/máx H',*np.percentile(h,[50,95,100]),'máximo em',common[h.argmax()])
    with (ROOT/'resultados/comparacao.csv').open('w',newline='') as stream:
        w=csv.writer(stream)
        w.writerow(['GPST','norte_python_m','leste_python_m','norte_rtklib_m','leste_rtklib_m',
                    'dif_norte_m','dif_leste_m','dif_altura_m','distancia_horizontal_m'])
        for k,x,y in zip(common,a,b):
            w.writerow([k,*x[:2],*y[:2],*np.round(x-y,5),round(np.linalg.norm((x-y)[:2]),5)])

if __name__=='__main__':
    compare()
