# IWV por GNSS • CEEU, Eusébio

Antes da primeira execução, consulte o [guia de instalação e dados](../README.md). Os relatórios são gerados localmente.

Abra resultados/IWV_CEEU.html no navegador. Selecione um dia, compare as duas curvas e consulte os valores com o cursor. Os links CSV baixam o período processado. A seleção do gráfico altera somente a visualização. Para gerar arquivos de um único dia, use --dia.

## Executar com Python 3.10 ou superior

    python3 iwv.py
    python3 iwv.py --dia 093
    python3 iwv.py --tdp entrada --sem-abrir
    python3 iwv.py --tm 290 --saida teste_tm
    python3 iwv.py --meteo estacao.csv --saida teste_local
    python3 testes.py

Use Python 3.10+ com a biblioteca padrão. Execute o preparador da pasta superior para criar `entrada/` e instalar `era5.json`. Para ler os arquivos completos, use `--tdp` com o caminho da pasta original do GipsyX.

Em --meteo use CSV separado por vírgulas, cabeçalho utc,temperatura_C,pressao_hPa e horários UTC como 2011-04-03T00:00:00, sem sufixo. Use pressão da estação na altura da antena, não a reduzida ao nível do mar. Cubra as épocas selecionadas, incluindo os 15 s anteriores à meia-noite GPST, com intervalos de até 1 h. --tm substitui a regressão por uma temperatura média ponderada fixa em kelvin. --dry substitui o DryZ original em metros. Use --saida para separar experimentos, pois execuções com o mesmo nome sobrescrevem relatórios anteriores.

## Dados e método

CEEU, dias 093–117 de 2011. O terceiro campo de .Station.CEEU.Trop.WetZ é a estimativa em metros, não um incremento a somar à priori de 0,1 m. O quarto campo é o sigma formal. O tempo TDP é tratado como segundos GPS desde 2000-01-01 12:00. A conversão para UTC subtrai 15 s exclusivamente para abril de 2011. O resumo segue os dias em GPST. Médias aritméticas sobre amostras disponíveis, sem preenchimento das lacunas GNSS.

1. Direto: IWV = K × WetZ.
2. Ajustado: ZTD = DryZ + WetZ. Adota-se o DryZ fixo de 2,2936092143 m encontrado em debug.tree e treesUsed/init.tree para a série toda. Os TDPs não registram DryZ individualmente. Verifique a configuração de cada sessão antes de uso científico. Se outro modelo seco já tiver sido aplicado, não use este ajuste sem revisar essa hipótese.
3. ZHD = 0,0022768 P / (1 − 0,00266 cos(2φ) − 0,00028 h), com P em hPa, latitude −3,87754880° e altura elipsoidal em km (0,02175). ZWD = ZTD − ZHD.
4. Tm = 70,2 + 0,72 Ts, ambas em K. É uma regressão de Bevis, sem calibração regional para Eusébio. K = 10⁸ / [461,522 (22,1 + 373900/Tm)]. O fator 10⁸ inclui a conversão de hPa para Pa. IWV = K × ZWD, em kg/m², numericamente igual à lâmina de água precipitável em mm. Não equivale a uma previsão de chuva.
5. O sigma parcial é K × sigma de WetZ. Não abrange temperatura, pressão, modelo seco, vieses GNSS nem outras fontes de incerteza. As duas curvas compartilham o mesmo WetZ e não constituem validação independente.

## Fontes

- Arquivos locais da estação CEEU, GipsyX 2.2, ceeuDDD1_smoothFinal.tdp. A pasta entrada contém apenas extratos para reprodução. Preserve os originais para auditoria.
- Dados meteorológicos de reanálise ERA5 (Copernicus/ECMWF) via Open-Meteo, CC BY 4.0, https://open-meteo.com/en/docs/historical-weather-api . Consulta em fonte_era5.txt. Grade retornada −4,0°, −38,5°, elevação solicitada 30,49 m (altitude ortométrica IBGE). Pressão superficial e temperatura a 2 m interpoladas linearmente de hora em hora para cada época GNSS. Não são observações locais. Cópia em era5.json.
- Conversão GNSS–IWV e constantes: https://essd.copernicus.org/articles/15/723/2023/ . Regressão de temperatura: Bevis et al. (1992), https://doi.org/10.1029/92JD01517 .
