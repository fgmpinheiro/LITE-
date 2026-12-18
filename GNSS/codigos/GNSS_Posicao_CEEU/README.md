# Posição GPS • CEEU, Eusébio

Antes da primeira execução, consulte o [guia de instalação e dados](../README.md). Os relatórios são gerados localmente.

Abra **resultados/CEEU.html** no navegador. Funciona offline. Selecione um dia ou o período completo. Passe o cursor no gráfico para consultar uma solução. A escala ±5 m detalha o comportamento usual sem descartar extremos. O botão de CSV aparece na vista diária. Os arquivos CSV usam vírgula como separador e ponto decimal.

## Recalcular no Linux

Na pasta deste projeto, execute:

    python3 posicao.py
    python3 posicao.py --dia 093
    python3 posicao.py --sem-abrir

A primeira opção processa todos os dias e abre o navegador. A segunda gera um relatório separado para um dia do ano. A terceira apenas grava os resultados. Use --obs e --sp3 para indicar diretórios alternativos. Cada execução substitui os CSVs dos dias selecionados. O relatório geral incorpora os dados no momento da execução. Recalcule todos os dias para renová-lo.

Python 3.10+ com biblioteca padrão e rnx2rtkp instalado no PATH. Também é possível fornecer o executável localmente em `bin/rnx2rtkp`.

## Método e limites

- Arquivos CEEU RINEX 2 ceeuDDDS.AAo e navegação .AAn em ../obs/euzebio. Use um arquivo diário por data. Produtos EMR em ../sp3/emrWWWWD.sp3, por semana e dia GPS. Inclui também os produtos vizinhos disponíveis para interpolação nas bordas.
- O RTKLIB resolve cada época independentemente por posicionamento pontual GPS (Q=5), com pseudodistâncias C1/P2 em combinação livre de ionosfera de primeira ordem, modelo troposférico de Saastamoinen, máscara de 10° e efemérides precisas. A fase da portadora e o GLONASS não entram no cálculo. Não é PPP.
- A partir da solução cartesiana ECEF em metros, o Python calcula latitude e longitude em graus decimais e altura elipsoidal no GRS80. A referência serve apenas à comparação. Fonte: Descritivo_ESTACAO_EUZEBIO.pdf, IBGE/RBMC, seção 3.1, CEEU 92450, SIRGAS2000 época 2000,4. XYZ = (4985392.763, -3954993.281, -428437.967) m.
- O vetor estimado menos a referência é projetado no plano tangente da estação. Norte positivo equivale ao aumento da latitude, leste positivo ao aumento da longitude. Horizontal = raiz de (N² + E²). RMS = raiz da média dos quadrados, sem remover a média. Médias e RMS ponderam igualmente cada solução válida. A altura é elipsoidal, sem redução ao marco.
- Sem propagação de velocidade da estação nem transformação entre a realização das órbitas e SIRGAS2000. Os desvios incluem esses efeitos e não isolam apenas o erro instrumental.
- O tempo é GPST. O gráfico interrompe as linhas quando o intervalo supera 16 s, conforme a amostragem de 15 s da série. Épocas sem solução não são interpoladas. Inspecione os picos junto com a coluna de satélites antes de usar os resultados.
