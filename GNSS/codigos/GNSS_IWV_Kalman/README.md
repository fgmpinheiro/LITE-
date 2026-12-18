# LITE • ZTD e IWV por fase GPS em Eusébio

Antes da primeira execução, consulte o [guia de instalação e dados](../README.md). Os relatórios são gerados localmente.

Abra **resultados/comparacao.html** no navegador. O painel é offline. Os menus alternam data, IWV ou ZTD, filtro direto ou suavizado e janela de convergência. As caixas de cor apenas ocultam curvas. As médias e diferenças sempre usam as mesmas épocas. Os CSVs incluem todas as datas, independentemente da seleção.

## Execução

Python 3.10+ e NumPy 2.x. Na pasta do aplicativo:

    python3 executar.py
    python3 executar.py --recalcular
    python3 executar.py --sem-abrir
    python3 testes.py

A primeira opção refaz a conversão e as métricas a partir dos resultados GNSS salvos, sem precisar do RTKLIB instalado. A segunda refaz também o LITE e o RTKLIB com os arquivos locais. Para executar só um motor use python3 fase.py ou python3 rtklib.py, depois python3 executar.py. Os resultados são substituídos na pasta deste aplicativo. Nenhuma etapa altera os projetos anteriores. Use --meteo caminho.csv com colunas utc,temperatura_C,pressao_hPa, ISO 8601 sem fuso em UTC e pressão na estação. A interpolação meteorológica exige intervalo de até 1 h e cobertura das bordas. O cálculo está restrito à estação e às datas indicadas.

Na primeira execução, prepare os insumos e use `python3 executar.py --recalcular`. O programa procura rnx2rtkp no PATH ou em `../GNSS_Posicao_CEEU/bin/`. Também é possível definir RNX2RTKP com o caminho absoluto. Os dados brutos, os extratos da pasta entrada e as séries processadas não são distribuídos pelo Git. A comparação usa o ajuste prévio do GipsyX.

## Estimação própria

motor.py adapta o leitor e a geometria do motor anterior. fase.py resolve um problema de estação fixa com observações não diferenciadas entre receptores. Usa as coordenadas do IBGE (4985392,763; −3954993,281; −428437,967 m), sem propagar velocidades. Não usa as estimativas SPP, GipsyX ou RTKLIB para inicializar ou corrigir o filtro.

1. Seleção GPS a cada 30 s (dados originais de 15 s), saúde na navegação, máscara 10°. As fases em ciclos são multiplicadas pelos comprimentos de onda. Em metros, P_IF = a C1 + b P2 e L_IF = a λ1 L1 + b λ2 L2, com a = f1²/(f1²−f2²) e b = 1−a.
2. Órbitas EMR interpoladas com 11 nós, relógios lineares, correção relativística, rotação terrestre, phase wind-up contínuo por arco, atitude nominal e PCO/PCV médios sem azimute da calibração IGS05. A maré sólida usa aproximação elástica de graus 2 e 3 em mares.py. Não inclui carga oceânica, movimento polar, rotação de atitude em eclipse, DCB C1/P1 ou gradientes horizontais. Não se usaram relógios de alta taxa. O SP3 de 15 minutos limita a solução por fase, especialmente entre nós.
3. O termo troposférico inclinado é m_w ZTD + (m_h − m_w) 2,30 m. Mapeamento Niell para baixas latitudes. O termo nominal de 2,30 m é usado somente na diferença das funções de mapeamento. A separação meteorológica posterior usa ZHD variável. Estado de 33 dimensões: ZTD e uma ambiguidade flutuante IF em metros por PRN. Elimina-se o relógio comum por diferenças em relação à fase do satélite mais alto na época, preservando as covariâncias. Não há fixação inteira.
4. ZTD inicial 2,55 ± 0,30 m. Passeio aleatório 6 mm/√h. Ambiguidades constantes por arco, reiniciadas com fase menos código e desvio de 100 m. Ruído empírico dependente de elevação, com termo comum ao código e à fase por satélite. Atualização de Joseph. Os desvios formais não representam a incerteza total.
5. Exige cinco satélites. Remove códigos a mais de 15 m da mediana das inovações. Reinicia ambiguidades por perda de lock, intervalo superior a 60 s, salto na fase livre de geometria acima de 10 cm ou inovação de fase discrepante acima de 1,5 m com pelo menos quatro arcos contínuos. Reinicia o filtro diariamente e após pausas superiores a 15 minutos. A suavização Rauch–Tung–Striebel (RTS) é retrospectiva, sem transmissão de ambiguidades através de reinícios. Não usar RTS como indicador de desempenho em tempo real.
6. RTKLIB executado em PPP Fixed (posição conhecida, sem ambiguidade inteira fixada), solução direta, GPS IF, estimativa de ZTD, máscara 10°, maré sólida, calibração ANTEX e mesmos produtos EMR. Extração de $TROP, qualidade 6, com posição PPP correspondente. Associação à época GPST nominal com tolerância de 0,05 s para as etiquetas corrigidas do receptor. As classificações de qualidade e os modelos internos dos dois motores não são idênticos.

## Conversão e comparação

GipsyX: ZTD = WetZ estimado + 2,2936092143 m. A parcela seca vem da configuração disponível e é assumida constante nos 25 dias. Confirme a hipótese por sessão antes de usar os valores absolutos em publicação. As órbitas e a estratégia do GipsyX original são distintas das soluções EMR. É referência de comparação, não verdade de campo.

Para todos os métodos: ZWD = ZTD − ZHD(P, φ, h). Tm = 70,2 + 0,72 Ts (K). IWV = 10⁸ ZWD / [461,522 (22,1 + 373900/Tm)] em kg/m² com ZWD em metros. Temperatura a 2 m e pressão superficial da reanálise ERA5 (Copernicus/ECMWF) via Open-Meteo, CC BY 4.0, grade retornada −4°, −38,5°, elevação solicitada 30,49 m. Interpolação linear horária em UTC (GPST − 15 s em abril de 2011). Tm é aproximada e a meteorologia não é medida localmente. Como a conversão é compartilhada, concordância em IWV não valida os dados meteorológicos.

- resultados/serie.csv inclui a união dos horários da grade de 300 s, sem interpolação GNSS. Vazio significa ausência. ZTD e ZWD em metros, IWV em kg/m². Os arquivos de cada motor no subdiretório correspondente preservam os resultados a 30 s. O sigma de cada método é formal e não é diretamente comparável.
- resultados/metricas.csv resume o período e cada dia. Interseção tripla antes e depois de retirar os primeiros 60 minutos diários e após lacunas superiores a 15 min de qualquer dos dois filtros diretos. Nenhum corte por diferença ao GipsyX. Não há garantia de convergência em uma hora. Médias com peso igual por época, viés A−B, MAE, RMSE, percentil 95 da diferença absoluta, correlação de Pearson. ZTD nas métricas em mm.
- Para o controle sem marés use `controle_sem_mares.py`. O arquivo `sem_mares/ppp.conf` registra a configuração correspondente do RTKLIB. Esse ensaio é separado do painel padrão.

## Referências e proveniência

- Calibração IGS05: https://files.igs.org/pub/station/general/igs05.atx
- RTKLIB: https://github.com/tomojitakasu/RTKLIB e https://www.rtklib.com/
- IERS Conventions 2010, cap. 7: https://iers-conventions.obspm.fr/chapter7.php
- Niell (1996), https://doi.org/10.1029/95JB03048
- Dados meteorológicos: https://open-meteo.com/en/docs/historical-weather-api e consulta em fonte_era5.txt.
- Conversão: https://essd.copernicus.org/articles/15/723/2023/ e https://doi.org/10.1029/92JD01517
