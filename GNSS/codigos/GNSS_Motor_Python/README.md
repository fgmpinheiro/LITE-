# Motor GPS em Python • CEEU, Eusébio

Antes da primeira execução, consulte o [guia de instalação e dados](../README.md). Os relatórios são gerados localmente.

Abra **resultados/completo/CEEU.html** no navegador. O gráfico funciona offline. Escolha o período ou um dia e mova o cursor para consultar uma época. Desmarque a escala ±5 m para ver extremos. A escala não altera as estatísticas. O CSV diário fica ao lado do relatório.

## Execução

Python 3.10+ e NumPy 2.x. A solução não chama executáveis de GNSS. No terminal desta pasta:

    python3 posicao.py
    python3 posicao.py --dia 093
    python3 posicao.py --dia 093 --sem ionosfera
    python3 posicao.py --dia 093 --sem troposfera sagnac
    python3 posicao.py --dia 093 --mascara 15
    python3 posicao.py --limite 0 --sem-abrir
    python3 testes.py

Sem --dia, processa todos os arquivos CEEU. Use --obs e --sp3 para indicar outros diretórios com os mesmos formatos. O padrão é ../obs/euzebio e ../sp3. Cada configuração possui uma pasta. Repetir a mesma configuração substitui os CSVs correspondentes. Reprocesse todos os dias para atualizar o HTML geral após alterações. O relatório geral já inclui os dados do gráfico.

## Modelo

1. motor.py lê RINEX 2 de 2011 da CEEU com L1 C1 L2 P2, uma sessão diária por data. Usa apenas códigos GPS C1 e P2. A navegação .11n fornece saúde e TGD do registro mais próximo pelo tempo de relógio, até 7.500 s. O TGD só entra na solução de frequência única. Não usa GLONASS, fase, PPP ou posição prévia do receptor.
2. Identifica arquivos emrWWWWD.sp3 por semana e dia GPS. Usa também os dias vizinhos disponíveis. Tempo de transmissão aproximado = etiqueta da recepção − C1/c − relógio SP3. Órbitas por Lagrange de grau 10 com 11 amostras de 900 s em eixos comuns. Relógios por interpolação linear. No início da série, sem arquivo anterior, mantém o relógio extremo por uma fração de segundo. Amostras ausentes invalidam o arco correspondente.
3. A correção periódica relativística é −2 r·v/c². A velocidade vem de diferença central de 1 s. A rotação da Terra durante a propagação é calculada com o tempo geométrico de voo. Esses termos são distintos da rotação dos nós durante a interpolação.
4. P_IF = (γ C1 − P2)/(γ − 1), γ = (1575,42/1227,60)². A combinação cancela a primeira ordem ionosférica e amplifica ruído. Saastamoinen usa atmosfera padrão e 70% de umidade relativa.
5. Para cada época, estima X, Y, Z e c·δt do receptor por mínimos quadrados iterativos. Parte de zero e inicia com cinco iterações sem máscara nem troposfera. Depois aplica máscara de 10° e peso inversamente proporcional à variância empírica 0,81 (1 + 1/s) + 0,01 + [0,3/(s+0,1)]² em m², com s = seno da elevação. A matriz geométrica sem pesos fornece HDOP, VDOP, PDOP, TDOP e GDOP.
6. Exige ao menos quatro satélites, matriz não singular, convergência da atualização abaixo de 0,1 mm, GDOP < 30 e raio geocêntrico entre 6.000 e 7.000 km. O modelo completo rejeita por padrão RMS dos resíduos pós-ajuste acima de 10 m. É uma escolha experimental, não uma garantia de integridade. Com quatro satélites não há redundância. Mesmo com cinco, resíduos pequenos podem acompanhar erros grandes. O limite não usa o erro verdadeiro.
7. posicao.py converte a solução para latitude e longitude em graus e altura elipsoidal no GRS80. A referência IBGE/RBMC, relatório CEEU seção 3.1, SIRGAS2000 época 2000,4, XYZ = (4985392,763, −3954993,281, −428437,967) m, entra somente depois da estimação. O erro é estimado menos referência, projetado em norte, leste e vertical. Sem propagação de velocidade, transformação de referencial, correção de centro de fase, viés diferencial C1/P1 ou redução ao marco. O desvio inclui esses efeitos.

## Experimentos

--sem aceita ionosfera (C1 com TGD em vez de C1/P2), troposfera, sagnac, relatividade (termo periódico) e relogio (retira do modelo de distância o relógio de satélite incluindo o termo relativístico, mantendo a correção para localizar a transmissão). O relógio do receptor continua estimado. Os ensaios --sem desativam por padrão o limite residual para evidenciar erros grandes. Use --limite 0 em todos os casos para comparação sem corte, ou defina explicitamente o mesmo limite em metros. Compare sempre épocas coincidentes. O ensaio sem relógios é um teste extremo e pode não convergir.

## Arquivos de saída

- CSV diário com tempo original de observação GPST, coordenadas, desvios em metros, número de satélites, relógio do receptor em ns, DOP e RMS dos resíduos. Separador vírgula e decimal ponto.
- residuos/AAAA-MM-DD.csv guarda resíduos observados menos calculados por PRN em metros, inclusive de candidatos rejeitados pelo limite. Campos vazios indicam ausência de medida usada ou de solução geométrica. O arquivo com sufixo _rejeitadas.csv guarda XYZ e RMS dos candidatos acima do limite.
- comparar.py é opcional. Lê apenas os CSVs de resultados/completo e de ../GNSS_Posicao_CEEU/resultados, sem executar RTKLIB. Associa os horários nominais em segundos inteiros da série de 15 s a etiquetas com até 10 ms adicionais e recusa duplicatas. Gera resultados/comparacao.csv. A concordância entre motores não mede a exatidão absoluta.
- testes.py confere os pesos de interpolação, a conversão geodésica, o ajuste de um receptor sintético com relógio conhecido, a relação entre DOPs e a rejeição de uma época com três satélites.
