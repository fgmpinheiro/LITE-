# Aplicativos GNSS do LITE

Os quatro programas trabalham com a estação CEEU (Eusébio, Ceará), de 3 a 27 de abril de 2011. Cada pasta contém o código, as instruções de execução e os limites do método.

| Aplicativo | O que calcula | Comando dentro da pasta |
| --- | --- | --- |
| [Posicionamento com RTKLIB](GNSS_Posicao_CEEU/) | Coordenadas por pseudodistância e desvios em relação ao IBGE | `python3 posicao.py` |
| [Motor próprio em Python](GNSS_Motor_Python/) | Posição, DOP e resíduos por satélite, com opções para desligar correções | `python3 posicao.py` |
| [IWV a partir do GipsyX](GNSS_IWV_CEEU/) | Vapor d’água integrado a partir de WetZ e meteorologia | `python3 iwv.py` |
| [ZTD e IWV com filtro de Kalman](GNSS_IWV_Kalman/) | Fase L1/L2, filtro direto e suavização RTS, com comparação entre LITE, GipsyX e RTKLIB | `python3 executar.py --recalcular` |

## Preparar o ambiente

Use Python 3.10 ou superior. Em um terminal, a partir de `GNSS/codigos`, execute:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r GNSS_Motor_Python/requirements.txt
(cd GNSS_Motor_Python && python3 testes.py)
```

O último comando testa o motor próprio com dados sintéticos. Para os dois programas que executam o RTKLIB, instale o [RTKLIB](https://github.com/tomojitakasu/RTKLIB) com o comando `rnx2rtkp` disponível no PATH. A versão usada foi 2.4.3 b34.

## Preparar os dados

Os dados de campo, produtos de órbita, executáveis e resultados ficam fora do Git. As entradas listadas abaixo são relativas a esta pasta. Quem já possui os diretórios de observações e órbitas pode criar links simbólicos locais com os nomes indicados.

- **Posicionamento e Kalman** usam `obs/euzebio/` com os pares RINEX 2 de observação e navegação, como `ceeu0931.11o` e `ceeu0931.11n`, e `sp3/` com produtos EMR, como `emr16300.sp3`. Inclua os dias vizinhos disponíveis.
- **IWV e Kalman** usam os 25 arquivos `ceeuDDD1_smoothFinal.tdp` e o `debug.tree` da estação. Confira se DryZ é constante nas sessões. Salve a resposta da [consulta ERA5](GNSS_IWV_CEEU/fonte_era5.txt) como `era5.json` ou informe meteorologia própria com `--meteo`.
- **Kalman** também usa a [calibração IGS05](https://files.igs.org/pub/station/general/igs05.atx). O preparador confere o SHA-256 da versão usada.

Para preparar as entradas dos dois aplicativos de IWV, substitua os caminhos pelos seus:

```bash
python3 preparar.py --tdp /caminho/para/euzebio --era5 /caminho/para/era5.json --atx /caminho/para/igs05.atx
```

O [preparador](preparar.py) aceita as três opções separadamente e preserva os originais. Para usar apenas a conversão de IWV, omita `--atx`. Os painéis HTML e os CSVs são gerados em `resultados/` dentro de cada aplicativo. Abra o HTML localmente após o processamento.

[Voltar ao projeto GNSS](../)
