"""Prepara cópias locais de insumos de apoio. Não envia dados pela rede."""
from pathlib import Path
from hashlib import sha256
import argparse
import json
import re

ROOT = Path(__file__).resolve().parent

def instalar(destino, dados):
    if destino.exists():
        if destino.read_bytes() != dados:
            raise FileExistsError(f'Arquivo diferente já existe em {destino}. Verifique antes de substituir.')
        return
    destino.parent.mkdir(parents=True, exist_ok=True)
    destino.write_bytes(dados)

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--tdp', type=Path, help='Pasta com os arquivos smoothFinal.tdp e debug.tree de CEEU')
    cli.add_argument('--era5', type=Path, help='Resposta JSON da consulta em fonte_era5.txt')
    cli.add_argument('--atx', type=Path, help='Arquivo de calibração igs05.atx')
    args = cli.parse_args()
    if not any(vars(args).values()):
        cli.error('Indique ao menos um insumo para preparar.')
    kalman = ROOT / 'GNSS_IWV_Kalman'
    apps = [ROOT / 'GNSS_IWV_CEEU', kalman]
    if args.atx:
        raw = args.atx.read_bytes()
        if sha256(raw).hexdigest() != 'b6d0f642d0732da90254ab843c2a21d78c7f4bb11f76a3f23a69b888aba94e9c':
            raise ValueError('A calibração não corresponde ao igs05.atx usado no estudo.')
        instalar(kalman / 'antenas.atx', raw)
    if args.era5:
        raw = args.era5.read_bytes()
        hourly = json.loads(raw)['hourly']
        for key in ('time','temperature_2m','surface_pressure'):
            if not hourly[key]:
                raise ValueError(f'Série meteorológica ausente: {key}')
        for app in apps:
            instalar(app / 'era5.json', raw)
    if args.tdp:
        lines = (args.tdp / 'debug.tree').read_text().splitlines()
        dry = [x for x in lines if re.match(r'\s*DryZ\s+\S+\s+#\s+\.Station\.CEEU\.Trop\.DryZ\b', x)]
        if len(dry)!=1:
            raise ValueError('Verifique DryZ em debug.tree.')
        entries = {'debug.tree': (dry[0]+'\n').encode()}
        for day in range(93,118):
            tdp = args.tdp / f'ceeu{day:03}1_smoothFinal.tdp'
            wet = [x for x in tdp.read_text().splitlines() if x.endswith('.Station.CEEU.Trop.WetZ')]
            if not wet:
                raise ValueError(f'WetZ ausente em {tdp}')
            entries[tdp.name] = ('\n'.join(wet)+'\n').encode()
        for app in apps:
            for name, data in entries.items():
                instalar(app / 'entrada' / name, data)
    print('Insumos preparados localmente.')

if __name__ == '__main__':
    main()
