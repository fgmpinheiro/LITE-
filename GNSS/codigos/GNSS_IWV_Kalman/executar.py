"""Entrada única para processar RINEX, refazer PPP e abrir o painel."""
import argparse
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parent
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--recalcular',action='store_true',help='Refazer estimação do LITE e RTKLIB usando arquivos externos.')
    parser.add_argument('--sem-abrir',action='store_true')
    parser.add_argument('--meteo',type=Path)
    a=parser.parse_args()
    if a.recalcular:
        for script in ('fase.py','rtklib.py'):
            subprocess.run([sys.executable,root/script],check=True)
    cmd=[sys.executable,root/'comparar.py']
    if a.sem_abrir: cmd+=['--sem-abrir']
    if a.meteo: cmd+=['--meteo',a.meteo.resolve()]
    subprocess.run(cmd,check=True)
