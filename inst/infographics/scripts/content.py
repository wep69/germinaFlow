#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Conteudo dos 24 infograficos do germinaFlow 0.5.0 (Fase 7B).

Regra: infografico QUANTITATIVO usa somente numeros congelados dos
relatorios das Fases 2-6 (working/FASE2..FASE6-relatorio.md), com a
fonte citada no proprio infografico e no catalogo. Os demais sao
ESQUEMATICOS e marcados como tais. Texto em ASCII, como no precedente
EcoOrd (evita problema de codificacao no tarball/atlas).

Blocos: ("sec", rotulo), ("para", texto), ("bullets", [..]),
("callout", texto), ("diagram", nome, kwargs)
"""
from svgkit import OI

B, O, G = OI["blue"], OI["orange"], OI["bluish_green"]
V, P, S = OI["vermillion"], OI["reddish_purple"], OI["sky_blue"]

THEMES = {
    "Dados e delineamento": B,
    "Indices classicos": G,
    "Tempo-ate-evento": V,
    "Comparacao e incerteza": S,
    "Hidrotermotempo, vigor e poder": O,
    "Relato e pacote": P,
}

INFOGRAPHICS = [
 dict(num=1, slug="censura-intervalar", theme="Dados e delineamento",
      title="A estrutura canonica: censura intervalar",
      subtitle="Contagem parcial por intervalo, linha final Inf obrigatoria",
      tipo="esquematico", fonte="",
      funcoes="GF_data(); GF_preflight()", vinhetas="",
      blocks=[
       ("sec", "FUNDAMENTO"),
       ("para", "Nao observamos o instante em que cada semente germina: "
                "observamos contagens em inspecoes. Cada semente germinou "
                "em algum ponto entre duas inspecoes — isso e censura "
                "intervalar, e e a estrutura que GF_data() declara uma "
                "unica vez e carrega por todas as analises."),
       ("diagram", "timeline", {}),
       ("sec", "O QUE GF_data() GUARDA"),
       ("bullets", [
         "Tabela de unidades: denominador declarado (sementes semeadas ou viaveis) — a escolha muda o percentual e fica registrada.",
         "Tabela longa unidade x intervalo: contagens parciais, com a linha final t_end = Inf para as que nao germinaram.",
         "Parcial ou acumulado declarado, com checagem de monotonicidade: acumulado decrescente e recusado com erro claro.",
         "Remocoes de sementes com regra declarada (censurar, nao germinada ou excluir) — ver infografico 11.",
       ]),
       ("callout", "Acumulado nao e dado bruto para inferencia: somar "
                   "inspecoes cria correlacao artificial. O parcial por "
                   "intervalo e a unidade de informacao."),
      ]),
 dict(num=2, slug="delineamento-unidade", theme="Dados e delineamento",
      title="Delineamento declarado e unidade experimental",
      subtitle="DIC, DBC ou fatorial — declarados uma vez, respeitados sempre",
      tipo="esquematico", fonte="",
      funcoes="GF_data(); GF_preflight()", vinhetas="",
      blocks=[
       ("sec", "FUNDAMENTO"),
       ("para", "O delineamento (inteiramente casualizado, blocos "
                "casualizados ou fatorial), a unidade experimental "
                "(placa, bandeja, rolo ou parcela) e o denominador sao "
                "declarados em GF_data() como objeto, nao como convencao "
                "na cabeca do analista."),
       ("diagram", "design", {}),
       ("sec", "CONSEQUENCIAS PRATICAS"),
       ("bullets", [
         "A incerteza e quantificada entre unidades experimentais — nunca entre sementes dentro da unidade.",
         "No DBC, o bootstrap reamostra blocos inteiros; no fatorial, as celulas sao as combinacoes dos fatores.",
         "Bloco pode entrar como efeito fixo ou estratificacao no modelo de tempo-ate-evento, com a regra registrada.",
         "Temperatura e potencial hidrico sao colunas de nivel de unidade, constantes dentro dela (modulo hidrotermal).",
       ]),
       ("callout", "Declarar o desenho uma vez elimina a classe inteira "
                   "de erros em que cada analise assume um desenho "
                   "diferente sem avisar."),
      ]),
 dict(num=3, slug="pseudorreplicacao", theme="Dados e delineamento",
      title="Pseudorreplicacao: sementes nao sao replicas",
      subtitle="O n do ensaio e o numero de unidades, nao o de sementes",
      tipo="esquematico", fonte="",
      funcoes="GF_data(); GF_bootstrap(); GF_compare()", vinhetas="",
      blocks=[
       ("sec", "O ERRO CLASSICO"),
       ("para", "Cem sementes numa placa compartilham umidade, "
                "temperatura e microambiente: nao sao 100 replicas "
                "independentes. Tratar semente como replica encolhe o "
                "erro-padrao e fabrica significancia."),
       ("diagram", "pseudo", {}),
       ("sec", "COMO O PACOTE IMPEDE"),
       ("bullets", [
         "Indices sao calculados por unidade; o resumo por celula usa media e IC bootstrap reamostrando unidades.",
         "O contexto bootstrap de sementes existe so como diagnostico: inferential = FALSE, com aviso de pseudorreplicacao.",
         "GF_compare() recusa bootstrap de sementes com erro claro e acionavel.",
         "No vigor, plantulas sao individuos medidos dentro da unidade — correlacoes sao entre unidades, nunca entre plantulas.",
       ]),
       ("callout", "Mais sementes por placa refina a placa; mais placas "
                   "refinam o tratamento. Sao perguntas diferentes — "
                   "ver poder, infografico 19."),
      ]),
 dict(num=4, slug="prevoo-preflight", theme="Dados e delineamento",
      title="Pre-voo: GF_preflight() antes de analisar",
      subtitle="Censura, plato, identificabilidade e replicacao em uma olhada",
      tipo="esquematico", fonte="",
      funcoes="GF_preflight(); GF_data()", vinhetas="",
      blocks=[
       ("sec", "O QUE ELE CHECA"),
       ("bullets", [
         "Fracoes germinada e censurada por celula; duracao do ensaio contra a censura.",
         "Plato final operacional e casos extremos: 0% ou 100% ja na primeira inspecao.",
         "Unidades por celula, com flags para bootstrap e para erro-padrao sandwich.",
         "Intervalos de inspecao irregulares e celulas sem nenhuma germinacao.",
       ]),
       ("diagram", "boxes_row", dict(items=[
         ("1. Dados", "GF_data() declara desenho, unidade e denominador", B),
         ("2. Pre-voo", "GF_preflight() sinaliza censura, plato e replicacao", O),
         ("3. Rota", "recomendacao registrada: indices, tempo-ate-evento ou hidrotermal", G),
       ])),
       ("sec", "POR QUE IMPORTA"),
       ("para", "A recomendacao de rota fica registrada no objeto, com o "
                "motivo. Ensaio curto sem plato pede tempo-ate-evento com "
                "P(t_fim); ensaio com plato e replicacao pede indices ou "
                "modelo completo. Nenhuma flag e silenciosa."),
       ("callout", "Diagnosticar antes de modelar: o pre-voo custa "
                   "segundos e evita estimar um plato que o ensaio nao viu."),
      ]),
 dict(num=5, slug="indices-classicos", theme="Indices classicos",
      title="Os 16 indices classicos, por unidade",
      subtitle="Capacidade, velocidade, uniformidade e sincronia — com IC entre unidades",
      tipo="quantitativo",
      fonte="FASE2-relatorio.md: GF_indices() entrega 16 indices por "
            "unidade (grp, gsi, timson, mgt, mgr, var/sd/cv do tempo, "
            "cvg, t10/t50/t90, uniformidade, sincronia Z, incerteza U).",
      funcoes="GF_indices(); GF_table(); GF_plot()", vinhetas="",
      blocks=[
       ("sec", "QUATRO PERGUNTAS, QUATRO FAMILIAS"),
       ("diagram", "boxes_grid", dict(cols=2, h=150, items=[
         ("Capacidade", "germinabilidade (grp) e quantis interpolados "
          "T10/T50/T90 com base declarada", B),
         ("Velocidade", "indice de Maguire (gsi), Timson, tempo medio "
          "(mgt), taxa media (mgr), Kotowski (cvg)", G),
         ("Dispersao do tempo", "variancia, desvio-padrao e CV do tempo "
          "de germinacao; uniformidade", O),
         ("Sincronia", "sincronia Z e incerteza U em bits: quao "
          "concentrada e a germinacao no tempo", P),
       ])),
       ("sec", "REGRAS DO PACOTE"),
       ("bullets", [
         "Cada indice traz formula e referencia no objeto; T50 do denominador e sempre entregue ao lado do T50 interpolado.",
         "Indice indefinido e NA com motivo registrado — nunca zero disfarcado (unidade sem germinacao nao tem tempo medio).",
         "Resumo por celula: media, DP, n, n definido e IC bootstrap reamostrando unidades, com B/seed registrados.",
         "Atencao ao nome: em outros pacotes, siglas iguais podem ser indices diferentes (colisao documentada na Fase 2).",
       ]),
      ]),
 dict(num=6, slug="conferencia-indices", theme="Indices classicos",
      title="Conferencia numerica dos indices",
      subtitle="SeedCalc 39/39 e GerminaR 27/27 dentro de 1e-8",
      tipo="quantitativo",
      fonte="FASE2-relatorio.md secao 2: SeedCalc 2.0.0 39/39 (dif. rel. "
            "max. 2,4e-16); GerminaR 2.1.8 27/27 (max. 1,389e-16); "
            "germinationmetrics 0.1.10 30/42, divergencias de definicao "
            "documentadas; tolerancia relativa 1e-8 declarada antes.",
      funcoes="GF_indices()", vinhetas="",
      blocks=[
       ("sec", "MESMAS CONTAGENS, TODOS OS PACOTES"),
       ("diagram", "hbars", dict(xmax=1.0, fmt="{:.3f}", rows=[
         ("SeedCalc 2.0.0: 39 de 39", 1.0, G),
         ("GerminaR 2.1.8: 27 de 27", 1.0, G),
         ("germinationmetrics: 30 de 42", 30/42, O),
       ])),
       ("sec", "AS 12 DIVERGENCIAS SAO DE DEFINICAO"),
       ("bullets", [
         "Base do T50 (Farooq e a nossa; Coolbear difere) e ancora (0,0) na interpolacao.",
         "Variancia do tempo com G-1; Timson na forma Khan & Ungar; CV do tempo em proporcao vs % (fator 100 exato).",
         "Casamento por definicao, nao por nome: ger_CVG do GerminaR e o CV do tempo; ger_GSP e o CVG de Kotowski.",
         "Nenhuma divergencia foi escondida nem corrigida para forcar igualdade.",
       ]),
       ("callout", "Conferir contra o ecossistema, com tolerancia "
                   "declarada antes, e o que separa indice certo de "
                   "indice plausivel."),
      ]),
 dict(num=7, slug="parametros-d-e-b", theme="Tempo-ate-evento",
      title="Anatomia da curva: d, e e b",
      subtitle="Fracao germinavel, mediana do modelo e uniformidade",
      tipo="esquematico", fonte="",
      funcoes="GF_tte(); GF_curve(); GF_tte_diag()", vinhetas="",
      blocks=[
       ("sec", "TRES PARAMETROS, TRES PERGUNTAS"),
       ("diagram", "curve_deb", {}),
       ("bullets", [
         "d: fracao germinavel — o plato. 1 - d e a fracao que nunca germina (dormencia, inviabilidade), nao censura.",
         "e: mediana do modelo, o T50 relativo a fracao germinavel — nao o tempo para 50% das sementes semeadas.",
         "b: inclinacao em torno de e — uniformidade/sincronia da germinacao no tempo.",
         "Estimandos por celula: d, e, b, T10/T50/T90 relativos a d e P(t) absoluto em tempos declarados.",
       ]),
       ("callout", "Confundir e com o T50 do denominador mistura "
                   "velocidade com capacidade. O pacote entrega os dois, "
                   "rotulados."),
      ]),
 dict(num=8, slug="tte-vs-anova", theme="Tempo-ate-evento",
      title="Tempo-ate-evento vs percentual final + ANOVA",
      subtitle="O percentual final joga fora o tempo — e a censura",
      tipo="esquematico", fonte="",
      funcoes="GF_tte(); GF_indices(); GF_compare()", vinhetas="",
      blocks=[
       ("sec", "O QUE CADA ROTA VE"),
       ("diagram", "curves_two", dict(labels=("rapida, plato alto",
                                              "lenta, plato baixo"))),
       ("bullets", [
         "Percentual final + ANOVA: um numero por unidade; ignora quando germinou, a censura intervalar e a fracao que nunca germina.",
         "Tempo-ate-evento: usa todas as inspecoes, separa capacidade (d) de velocidade (e) e uniformidade (b).",
         "Dois tratamentos com o mesmo percentual final podem diferir em velocidade — e vice-versa.",
         "A curva de Hill sobre acumulados (GF_curve()) e so descritiva: minimos quadrados ignoram a censura; a assintota nao e d identificado.",
       ]),
       ("callout", "ANOVA sobre indices continua disponivel via "
                   "GF_indices() + GF_compare(); a diferenca e que agora "
                   "a escolha e declarada, nao herdada."),
      ]),
 dict(num=9, slug="equivalencia-drmte", theme="Tempo-ate-evento",
      title="Equivalencia com o motor drcte: delta = 0",
      subtitle="Orquestrar o motor validado, nao reimplementa-lo",
      tipo="quantitativo",
      fonte="FASE3-relatorio.md secao 3: GF_tte() vs drcte::drmte() "
            "direto, diferenca maxima de coeficientes 0 no modelo "
            "restrito, no saturado e nos 4 datasets do drcSeedGerm "
            "(rape, hordeum, phalaris, barley).",
      funcoes="GF_tte(); GF_tte_diag()", vinhetas="",
      blocks=[
       ("sec", "O ADAPTADOR NAO MUDA O NUMERO"),
       ("diagram", "boxes_row", dict(items=[
         ("GF_data()", "desenho e censura intervalar declarados", B),
         ("adaptador unico", "traduz para o motor e confere o modelo declarado", O),
         ("drcte::drmte()", "motor validado de tempo-ate-evento", G),
       ])),
       ("bullets", [
         "Diferenca maxima de coeficientes = 0: restrito, saturado e os 4 datasets do drcSeedGerm.",
         "O adaptador recusa substituicao silenciosa de modelo pelo motor (achado do spike da Fase 3) com erro claro.",
         "Sem drcte instalado, degradacao graciosa: mensagem acionavel, nao erro criptico; GF_tte_diag() (Turnbull + AFT) nao depende do motor.",
         "Recuperacao com verdade conhecida e ICs cobrindo a verdade na verificacao independente (Fase 3).",
       ]),
       ("callout", "O valor do pacote e a camada design-aware e "
                   "auditavel sobre o motor — nao um segundo motor "
                   "competindo com ele."),
      ]),
 dict(num=10, slug="plato-identificabilidade", theme="Tempo-ate-evento",
      title="Plato e identificabilidade de d",
      subtitle="G(t_fim) >= 0,90: a fracao do plato ja observada",
      tipo="quantitativo",
      fonte="FASE4-relatorio.md secao 3: criterio antigo identificava "
            "15,8% das celulas (erro de d 0,025 vs 0,027); novo "
            "G(t_fim) >= 0,90 identifica 90,9% (erro 0,024 vs 0,051; "
            "P(|erro| > 0,05) 0,11 vs 0,45; 2.092 celula-replicas).",
      funcoes="GF_tte(); GF_preflight(); GF_compare()", vinhetas="",
      blocks=[
       ("sec", "SEM PLATO, d E EXTRAPOLACAO"),
       ("diagram", "plateau", {}),
       ("sec", "CRITERIO CALIBRADO POR SIMULACAO"),
       ("diagram", "hbars", dict(xmax=1.0, rows=[
         ("celulas identificadas: criterio antigo", 0.158, V),
         ("celulas identificadas: G(t_fim) >= 0,90", 0.909, G),
         ("P(|erro de d| > 0,05): identificadas", 0.11, B),
         ("P(|erro de d| > 0,05): sinalizadas", 0.45, V),
       ])),
       ("bullets", [
         "Celula sinalizada entrega P(t_fim) como estimando alternativo — nunca d pontual sem aviso.",
         "GF_compare() exclui celula sinalizada da comparacao de d, registrando o motivo.",
       ]),
      ]),
 dict(num=11, slug="remocoes", theme="Tempo-ate-evento",
      title="Remocoes de sementes: a regra importa",
      subtitle="Censurar, contar como nao germinada ou excluir — vies medido",
      tipo="quantitativo",
      fonte="FASE3-relatorio.md secao 1 (spike B, R = 200 replicas): "
            "remocao nao-informativa censurada, vies de d -0,0015; "
            "excluir, vies de e -0,138; nao germinada, vies de d "
            "-0,210. Mortas identificadas como nao germinadas: -0,0015.",
      funcoes="GF_data(); GF_tte()", vinhetas="",
      blocks=[
       ("sec", "VIES MEDIDO, NAO PRESUMIDO"),
       ("diagram", "hbars", dict(xmax=0.22, fmt="{:.4f}", rows=[
         ("remocao censurada: |vies de d|", 0.0015, G),
         ("mortas = nao germinadas: |vies de d|", 0.0015, G),
         ("excluir do denominador: |vies de e|", 0.138, O),
         ("remocao = nao germinada: |vies de d|", 0.210, V),
         ("mortas censuradas: vies de d", 0.150, V),
       ])),
       ("bullets", [
         "Padrao removals = \"censor\": remocao nao-informativa vira censura a direita no intervalo da remocao.",
         "Semente morta identificada e outro caso: contar como nao germinada e o correto; censurar infla d.",
         "A escolha e declarada no argumento e registrada no objeto — o leitor sabe qual regra gerou o numero.",
       ]),
       ("callout", "Regra de remocao e decisao cientifica com vies "
                   "quantificado, nao detalhe de planilha."),
      ]),
 dict(num=12, slug="contrastes-escalas", theme="Comparacao e incerteza",
      title="Comparacao: contrastes e escalas",
      subtitle="Razao de chances para d, razao para e, diferenca sempre ao lado",
      tipo="esquematico", fonte="",
      funcoes="GF_compare(); GF_table(); GF_plot()", vinhetas="",
      blocks=[
       ("sec", "ESCALA DE INFERENCIA DECLARADA"),
       ("diagram", "boxes_grid", dict(cols=3, h=150, items=[
         ("logit", "d, P(t), germinabilidade, sincronia: contraste = "
          "razao de chances (OR)", B),
         ("log", "e/T50, quantis, b e indices positivos: contraste = "
          "razao", G),
         ("identidade", "incerteza U e uniformidades: contraste = "
          "diferenca", P),
       ])),
       ("bullets", [
         "A diferenca na escala natural vai sempre ao lado do contraste primario — OR sem diferenca esconde magnitude.",
         "Familia declarada (pares x estimandos) com Holm por padrao; Bonferroni simultaneo, BH ou nenhum disponiveis.",
         "Fonte unica de incerteza por linha, registrada: bootstrap do ajuste, objeto GF_bootstrap() ou bootstrap novo. Sandwich nunca misturado.",
         "Guarda de meia semente no logit registrada por contraste; celula com d nao identificado sai para $excluded com motivo.",
       ]),
       ("callout", "Letras de agrupamento dependem de rota publica no "
                   "ScottKnottX (decisao pendente); theta/vcov ja saem "
                   "prontos de GF_compare()."),
      ]),
 dict(num=13, slug="bootstrap-contextos", theme="Comparacao e incerteza",
      title="Bootstrap em contextos",
      subtitle="Reamostrar o que? A resposta muda a pergunta",
      tipo="esquematico", fonte="",
      funcoes="GF_bootstrap(); GF_compare()", vinhetas="",
      blocks=[
       ("sec", "SEIS CONTEXTOS, SEIS PERGUNTAS"),
       ("diagram", "boxes_grid", dict(cols=3, h=158, items=[
         ("units", "unidades dentro da celula: incerteza entre "
          "unidades (inferencial)", B),
         ("blocks", "blocos inteiros no DBC: respeita o desenho "
          "bloqueado", G),
         ("strata", "dentro de estratos declarados, sem misturar "
          "ambientes", S),
         ("seeds", "sementes: so diagnostico de pseudorreplicacao, "
          "nao inferencial", V),
         ("parametric", "do modelo ajustado: incerteza sob o modelo", O),
         ("permutation", "distribuicao nula para teste; IC = NA", P),
       ])),
       ("bullets", [
         "Cada contexto documenta unidade de reamostragem, o que mede e o que nao mede.",
         "Metodos: t-inflado (padrao), percentil, normal e BCa (units/blocks); B/seed/B.used/B.failed registrados.",
         "Contexto nao-inferencial e sinalizado na tabela, no grafico e no alt text — nunca disfarcado de IC.",
       ]),
      ]),
 dict(num=14, slug="cobertura-ic", theme="Comparacao e incerteza",
      title="Cobertura de IC: percentil subcobre, t corrige",
      subtitle="Com poucas unidades, o percentil promete 95% e entrega 83%",
      tipo="quantitativo",
      fonte="FASE4-relatorio.md secao 2: DIC agrupado, percentil d "
            "0,828 [0,805-0,850], e 0,835, b 0,836, P(14) 0,825; "
            "t-inflado d 0,951, e 0,929, b 0,933, P(14) 0,938 "
            "(B = 99; NREP = 200 nos cenarios principais).",
      funcoes="GF_compare(); GF_bootstrap(); GF_tte(); GF_indices()",
      vinhetas="",
      blocks=[
       ("sec", "COBERTURA MEDIDA (NOMINAL 0,95)"),
       ("diagram", "hbars", dict(xmax=1.0, ref=0.95,
                                 ref_label="nominal 0,95", rows=[
         ("percentil: d", 0.828, V),
         ("percentil: e", 0.835, V),
         ("percentil: P(14)", 0.825, V),
         ("t-inflado: d", 0.951, G),
         ("t-inflado: e", 0.929, G),
         ("t-inflado: P(14)", 0.938, G),
       ])),
       ("bullets", [
         "Com 4 unidades/celula (o padrao da area), o percentil cai para 0,77-0,83; o t-inflado fica em 0,949 para d.",
         "Funcoes novas nascem com t-inflado; migrar o padrao percentil de GF_tte()/GF_indices() muda numeros e e decisao registrada pendente.",
         "Subcobertura medida e documentada vale mais que cobertura presumida.",
       ]),
      ]),
 dict(num=15, slug="cobertura-dbc", theme="Comparacao e incerteza",
      title="Limitacao declarada: cobertura no DBC/fatorial",
      subtitle="Mesmo com t, blocos sao poucas entidades de reamostragem",
      tipo="quantitativo",
      fonte="FASE4-relatorio.md secao 2: DBC/fatorial com intervalo t, "
            "cobertura 0,906 (4 blocos) e 0,874 (8 blocos); falhas de "
            "refit DBC 0,94/99 (4 blocos) e 0,06/99 (8 blocos); DIC "
            "B.failed = 0 em todos os cenarios.",
      funcoes="GF_bootstrap(); GF_compare()", vinhetas="",
      blocks=[
       ("sec", "ABAIXO DO NOMINAL, SEM ESCONDER"),
       ("diagram", "hbars", dict(xmax=1.0, ref=0.95,
                                 ref_label="nominal 0,95", rows=[
         ("DIC t-inflado: d", 0.951, G),
         ("DBC/fatorial t: 4 blocos", 0.906, O),
         ("DBC/fatorial t: 8 blocos", 0.874, V),
       ])),
       ("bullets", [
         "Blocos inteiros sao poucas entidades e o refit em desenho bloqueado e mais fragil — falhas contadas em B.failed, por cenario.",
         "No DIC, B.failed = 0 inclusive nos extremos (d = 0,98/0,15) e no ensaio curto.",
         "Cenarios secundarios com NREP 50-100 por quota de CPU, com ICs de Monte Carlo declarados.",
       ]),
       ("callout", "Limitacao conhecida e quantificada: o usuario de "
                   "DBC sabe que o IC e otimista e pode planejar mais "
                   "blocos (infografico 19)."),
      ]),
 dict(num=16, slug="hidrotermotempo", theme="Hidrotermotempo, vigor e poder",
      title="Hidrotermotempo: Tb, Psi_b(50) e theta_HT",
      subtitle="Limiares fisiologicos, nao so curvas ajustadas",
      tipo="esquematico", fonte="",
      funcoes="GF_hydrothermal()", vinhetas="",
      blocks=[
       ("sec", "DOIS LIMIARES E UMA CONSTANTE"),
       ("diagram", "hydro", {}),
       ("bullets", [
         "Psi_b(50): potencial hidrico base mediano — abaixo dele, metade da fracao germinavel nao germina.",
         "Tb: temperatura base — abaixo dela, a taxa de germinacao zera no regime subotimo.",
         "theta_HT: constante hidrotermal — o acumulo (Psi - Psi_b)(T - Tb) x tempo necessario para germinar.",
         "Parametrizacao sem confusao: Psi_b (limiar) nao e Psi_b(50); o derivado Psi_b(50) = Psi_b + sigma*log(2) tem IC proprio e rotulo.",
       ]),
       ("callout", "Starts derivados dos dados, multi-start com logLik e "
                   "bounds fisiologicos registrados: parametro no bordo "
                   "sai como nao identificado, nunca como pontual."),
      ]),
 dict(num=17, slug="hidrotermal-recuperacao",
      theme="Hidrotermotempo, vigor e poder",
      title="Recuperacao hidrotermal e o par Tb x Theta",
      subtitle="Realizacoes unicas: o que cobriu, o que nao cobriu",
      tipo="quantitativo",
      fonte="FASE5-relatorio.md secao 2: hidrotempo cobriu todos os "
            "parametros; termico Tb 5->5,400 [5,005;5,795] e ThetaT "
            "60->56,91 nao cobriram; HTTEM Tb 5->6,154 e ThetaHT "
            "25->22,58 nao cobriram; HTTnorm.M cobriu todos.",
      funcoes="GF_hydrothermal()", vinhetas="",
      blocks=[
       ("sec", "VERDADE CONHECIDA, IC BOOTSTRAP POR UNIDADE"),
       ("diagram", "forest", dict(ref=5.0, xlabel="Tb estimado, IC bootstrap (verdade = 5)", rows=[
         ("termico: Tb estimado", 5.400, 5.005, 5.795, V),
         ("HTTEM: Tb estimado", 6.154, 5.183, 7.125, V),
         ("HTTnorm.M: Tb estimado", 4.940, 3.597, 6.282, G),
       ])),
       ("bullets", [
         "Tb e Theta sao correlacionados: errar um compensa o outro — nao cobriram juntos em 2 de 4 recuperacoes.",
         "Hidrotempo e HTTnorm.M cobriram todos os parametros nestas realizacoes (B = 99; HTTnorm.M B = 19).",
         "HTTnorm.BS e fracamente identificado no subconjunto de hordeum: relatado, nao mascarado; preferir HTTnorm.M.",
         "Sem estudo de cobertura confirmatorio nesta fase — e realizacao unica, nao garantia de 95%.",
       ]),
      ]),
 dict(num=18, slug="vigor", theme="Hidrotermotempo, vigor e poder",
      title="Vigor de plantulas ligado a germinacao",
      subtitle="Sako/Castan por unidade, conferido contra o SeedCalc",
      tipo="quantitativo",
      fonte="FASE5-relatorio.md secao 3: cross-check GF_vigor() vs "
            "SeedCalc PlantCalc() em 8 unidades, diferenca absoluta "
            "maxima 0; correlacao vigor x germinabilidade entre "
            "unidades (n = 16): pooled r = 0,939, cell-centred 0,544.",
      funcoes="GF_vigor(); GF_compare(); GF_bootstrap()", vinhetas="",
      blocks=[
       ("sec", "COMPRIMENTO VIRA INDICE — POR UNIDADE"),
       ("diagram", "seedling", {}),
       ("bullets", [
         "Diferenca maxima contra o SeedCalc = 0 em growth, uniformidades e vigor (8 unidades, com plantulas mortas).",
         "Tabela conjunta por celula/lote: capacidade (d), velocidade (e/T50), uniformidade (b) e vigor lado a lado.",
         "Correlacao pooled (0,939) e inflada pelo tratamento; cell-centred (0,544) e a leitura defensavel.",
         "Indefinido e NA com motivo (sem plantulas, 1 plantula para SD/CV) — nunca zero disfarcado.",
       ]),
      ]),
 dict(num=19, slug="poder-unidades", theme="Hidrotermotempo, vigor e poder",
      title="Poder: unidades vencem sementes",
      subtitle="De 0,220 a 0,850 mudando o desenho, nao o efeito",
      tipo="quantitativo",
      fonte="FASE5-relatorio.md secao 3: grade sandwich d 0,70->0,85, "
            "NREP = 200; poder 0,220 (4 unid. x 25 sem.) ate 0,850 "
            "[0,793;0,896] (12 x 50, recomendacao); tipo I 0,045-0,058.",
      funcoes="GF_power()", vinhetas="",
      blocks=[
       ("sec", "MESMO EFEITO, DESENHOS DIFERENTES"),
       ("diagram", "power", dict(
         xlabel="unidades por celula (sementes/unidade no rotulo)",
         series=[("extremos: 4x25 -> 12x50", [(4, 0.220), (12, 0.850)], B)])),
       ("bullets", [
         "Grade completa unidades x sementes x duracao, com verdade conhecida e censura intervalar na grade de inspecoes.",
         "Falhas de ajuste contam como nao-rejeicoes no poder headline (regra declarada), com poder condicional ao lado.",
         "IC de Monte Carlo (Clopper-Pearson) para cada poder; custo por cenario registrado.",
         "Recomendacao = menor cenario que atinge o alvo — ou NA explicito se nenhum atinge.",
       ]),
       ("callout", "Planejar com GF_power() antes de semear e mais "
                   "barato que descobrir depois que 4 placas nao bastam."),
      ]),
 dict(num=20, slug="poder-duracao", theme="Hidrotermotempo, vigor e poder",
      title="Poder e duracao: ensaio curto confunde d com velocidade",
      subtitle="7 dias: poder 0,000; 21 dias: 0,705 (mesmo efeito)",
      tipo="quantitativo",
      fonte="FASE5-relatorio.md secao 3: e = 6, delta_d = 0,15; poder "
            "por duracao 7 d -> 0,000 (47/200 falhas), 10 d -> 0,020, "
            "14 d -> 0,340, 21 d -> 0,705.",
      funcoes="GF_power(); GF_preflight(); GF_tte()", vinhetas="",
      blocks=[
       ("sec", "ENCERRAR CEDO CUSTA O PLATO"),
       ("diagram", "power", dict(xlabel="duracao do ensaio (dias)",
         series=[("poder para delta_d", [(7, 0.000), (10, 0.020),
                                          (14, 0.340), (21, 0.705)], V)])),
       ("bullets", [
         "Sem plato observado, d e velocidade se confundem: o efeito em d some dentro da extrapolacao.",
         "Aos 7 dias, 47/200 ajustes falharam — falha contada, nao descartada em silencio.",
         "Duracao e dimensao do planejamento, ao lado de unidades e sementes por unidade.",
       ]),
       ("callout", "Se o ensaio precisa ser curto, o estimando honesto "
                   "e P(t_fim) — e GF_power() quantifica o preco."),
      ]),
 dict(num=21, slug="tabelas-graficos-alt", theme="Relato e pacote",
      title="Tabelas, graficos e alt text auditaveis",
      subtitle="GF_table() e a versao textual; GF_plot() e editavel; alt text vem dos dados",
      tipo="esquematico", fonte="",
      funcoes="GF_table(); GF_plot(); GF_plot_alt_text(); GF_save_plot()",
      vinhetas="",
      blocks=[
       ("sec", "TRES VISTAS DO MESMO OBJETO"),
       ("diagram", "boxes_row", dict(items=[
         ("GF_table()", "formato longo unificado: estimativa, IC, metodo, n, flag", B),
         ("GF_plot()", "ggplot editavel, Okabe-Ito + forma/linha, banda entre unidades", G),
         ("alt text", "gerado dos dados desenhados; sidecar .alt.txt ao salvar", P),
       ])),
       ("bullets", [
         "Numeros copiados dos objetos, nunca recomputados com outro metodo; cada coluna definida em atributos da tabela.",
         "Flags explicitos: d nao identificado, parametro no bordo, indice indefinido com motivo, IC degenerado, contexto nao-inferencial.",
         "Floresta de contrastes: referencia 1 para OR/razao, 0 para diferenca; excluidos citados na caption.",
         "Indefinido aparece como linha anotada na figura — nunca omitido em silencio.",
       ]),
       ("callout", "Figura densa demais? A tabela e o alt text sao "
                   "autoritativos; a figura e o panorama."),
      ]),
 dict(num=22, slug="fluxo-trabalho", theme="Relato e pacote",
      title="Fluxo de trabalho do germinaFlow",
      subtitle="15 funcoes publicas, um desenho declarado do inicio ao relato",
      tipo="esquematico", fonte="",
      funcoes="GF_data(); GF_preflight(); GF_indices(); GF_tte(); "
              "GF_compare(); GF_bootstrap(); GF_hydrothermal(); "
              "GF_vigor(); GF_power(); GF_table(); GF_plot()",
      vinhetas="",
      blocks=[
       ("sec", "DO DADO AO RELATO"),
       ("diagram", "boxes_grid", dict(cols=3, h=150, items=[
         ("1. Declarar", "GF_data(): desenho, unidade, denominador, "
          "censura intervalar", B),
         ("2. Diagnosticar", "GF_preflight(): censura, plato, "
          "replicacao, rota", O),
         ("3. Descrever", "GF_indices() e GF_curve(): indices por "
          "unidade, curva descritiva", G),
         ("4. Modelar", "GF_tte(), GF_hydrothermal(), GF_vigor(): "
          "estimandos com IC", V),
         ("5. Comparar", "GF_compare() + GF_bootstrap(): contrastes, "
          "familia, contextos", S),
         ("6. Relatar", "GF_table(), GF_plot(), alt text e "
          "GF_power() para o proximo ensaio", P),
       ])),
       ("bullets", [
         "Cada objeto guarda B/seed/B.used/B.failed, escolhas e motivos — o relato nao depende de memoria.",
         "Tres exemplos executados por funcao publica: ecologico/dormencia, agronomico/lotes e diagnostico com verdade conhecida.",
       ]),
      ]),
 dict(num=23, slug="estado-da-arte", theme="Relato e pacote",
      title="Estado da arte: orquestrar, nao reinventar",
      subtitle="Motores validados embaixo, camada design-aware em cima",
      tipo="esquematico", fonte="",
      funcoes="GF_tte(); GF_hydrothermal(); GF_indices(); GF_vigor()",
      vinhetas="",
      blocks=[
       ("sec", "O ECOSSISTEMA JA TEM MOTORES"),
       ("diagram", "boxes_grid", dict(cols=2, h=148, items=[
         ("drcte / drcSeedGerm", "tempo-ate-evento com censura "
          "intervalar e modelos hidrotermais (motor do GF_tte)", V),
         ("SeedCalc / GerminaR", "indices classicos e vigor; "
          "conferencia numerica na Fase 2", G),
         ("germinationmetrics", "catalogo amplo de indices e curva "
          "de Hill sobre acumulados", O),
         ("survival", "Turnbull (NPMLE) e AFT sem cura no "
          "diagnostico independente", B),
       ])),
       ("sec", "A LACUNA QUE O germinaFlow OCUPA"),
       ("bullets", [
         "Nenhum deles declara delineamento (bloco, fatorial) e unidade experimental carregados por toda a analise.",
         "Incerteza entre unidades com cobertura medida, comparacao com familia/escalas e relato auditavel sao a camada nova.",
         "Motores em Suggests com degradacao graciosa: sem drcte, o pacote avisa e o diagnostico continua.",
       ]),
      ]),
 dict(num=24, slug="checklist-relato", theme="Relato e pacote",
      title="Checklist de relato de um ensaio de germinacao",
      subtitle="O que o leitor precisa para reproduzir e julgar",
      tipo="esquematico", fonte="",
      funcoes="GF_table(); GF_plot_alt_text(); GF_preflight()",
      vinhetas="",
      blocks=[
       ("sec", "ANTES DE SUBMETER, CONFIRA"),
       ("diagram", "checklist", dict(items=[
         "Delineamento, unidade experimental e denominador declarados",
         "Inspecoes e duracao; plato observado ou P(t_fim) reportado",
         "Regra de remocoes e fracao censurada",
         "Estimandos rotulados: d, e (T50 de d), P(t), indices com base",
         "Metodo de IC, B/seed/B.failed e contexto de bootstrap",
         "Familia de contrastes e ajuste de multiplicidade",
         "Flags: d nao identificado, bordo, indefinidos com motivo",
         "Alt text e tabela que sustentam cada figura",
       ])),
       ("sec", "LIMITACOES E DECISOES PENDENTES (DECLARADAS)"),
       ("bullets", [
         "Cobertura DBC/fatorial abaixo do nominal; HTTnorm.BS fracamente identificado; sem cobertura confirmatoria Tb x Theta.",
         "Letras de agrupamento e migracao percentil->t aguardam decisao — registradas, nao implementadas em silencio.",
       ]),
      ]),
]

# Blocos complementares (inseridos antes do callout final): leitura
# pratica de cada tema, sem numeros novos alem dos ja citados/fonte.
EXTRA = {
 1: [("sec", "NA PRATICA"),
     ("bullets", [
       "Registre contagens parciais por inspecao; se a planilha e acumulada, declare acumulado e o pacote converte conferindo monotonicidade.",
       "A linha t_end = Inf nao e enfeite: e ela que separa 'ainda nao germinou' de 'nunca germinara' no modelo.",
       "Denominador viavel (teste de tetrazolio, por exemplo) muda a pergunta: germinacao entre viaveis, nao entre semeadas."])],
 2: [("sec", "NA PRATICA"),
     ("bullets", [
       "Casualizacao de verdade no DIC: tratamentos sorteados nas unidades, nao fileiras arrumadas por tratamento.",
       "No DBC, cada bloco contem todos os tratamentos; o bloco absorve o gradiente (bancada, prateleira, lote).",
       "Fatorial responde interacao: o efeito de um fator depende do nivel do outro — celula e a combinacao."])],
 3: [("sec", "COMO DETECTAR"),
     ("bullets", [
       "Desconfie de erro-padrao minusculo com poucas placas: provavelmente o n usado foi o de sementes.",
       "Pergunte sempre: quantas unidades independentes por tratamento? Esse e o n que sustenta a inferencia.",
       "O contexto seeds do GF_bootstrap() mostra o tamanho da ilusao: compare o IC diagnostico com o IC entre unidades."])],
 4: [("sec", "SINAIS DE ALERTA"),
     ("bullets", [
       "Censura alta + sem plato: d nao identificado; reporte P(t_fim) e considere ensaio mais longo.",
       "Poucas unidades por celula: IC bootstrap fragil — o pre-voo sinaliza antes da analise, nao depois.",
       "100% na primeira inspecao: velocidade nao e estimavel nessa grade; inspecoes mais cedo no proximo ensaio."])],
 5: [("sec", "COMO LER"),
     ("bullets", [
       "Capacidade sem velocidade engana: lote que germina tudo, mas tarde, pode falhar no campo.",
       "Velocidade sem uniformidade tambem: media rapida com dispersao alta gera stand desuniforme.",
       "Compare indices com GF_compare(): familia declarada e IC entre unidades, nao letras sobre medias soltas."])],
 6: [("sec", "O QUE ISSO GARANTE"),
     ("bullets", [
       "Formula certa nao basta: implementacao conferida contra tres pacotes, com tolerancia declarada antes.",
       "Divergencia de definicao documentada vira escolha consciente do usuario, nao surpresa no manuscrito.",
       "Ao citar um indice, cite a definicao (base do T50, forma do Timson), nao so a sigla."])],
 7: [("sec", "FAMILIAS DE CURVA"),
     ("bullets", [
       "Log-logistica (padrao), log-normal e Weibull: mesma leitura d/e/b, caudas diferentes.",
       "Em Weibull, e e parametro de escala, nao mediana — o pacote corrige o T50 e rotula.",
       "Bloco pode deslocar e (velocidade) sem tocar d: params_by declara o que varia por celula."])],
 8: [("sec", "QUANDO CADA ROTA"),
     ("bullets", [
       "Triagem rapida com plato claro: indices + comparacao resolvem e sao faceis de comunicar.",
       "Dormencia, ensaio curto ou censura forte: tempo-ate-evento separa o que o percentual mistura.",
       "As duas rotas sobre os mesmos dados declarados: a divergencia entre elas tambem e informacao."])],
 9: [("sec", "POR QUE NAO REIMPLEMENTAR"),
     ("bullets", [
       "Motor novo competiria com anos de validacao do drcte — e perderia em casos-limite raros.",
       "A camada do germinaFlow e desenho, guardas, estimandos e relato: onde estava a lacuna.",
       "Equivalencia delta = 0 e teste de regressao permanente: se o motor mudar, a suite acusa."])],
 10: [("sec", "DECISAO NO ENSAIO"),
      ("bullets", [
        "G(t_fim) abaixo de 0,90: prolongue o ensaio se possivel; se nao, reporte P(t_fim) com o flag.",
        "O criterio antigo (zero eventos nas ultimas inspecoes) era conservador e pouco informativo — foi substituido com registro.",
        "Nunca compare d de celula sinalizada com d identificado como se fossem o mesmo estimando."])],
 11: [("sec", "NA BANCADA"),
      ("bullets", [
        "Anote remocao com data e motivo: contaminada removida nao e o mesmo que morta identificada.",
        "Remocao informativa (so as piores saem) quebra qualquer regra — o registro permite julgar.",
        "A fracao removida entra no relato (checklist, infografico 24)."])],
 12: [("sec", "COMO LER UM CONTRASTE"),
      ("bullets", [
        "OR de d maior que 1: chances de germinar maiores no comparador; confira a diferenca natural ao lado.",
        "Razao de e menor que 1: germinacao mais rapida (mediana menor), nao pior.",
        "p ajustado sem familia declarada nao significa nada: pares x estimandos definem a familia."])],
 13: [("sec", "ESCOLHENDO O CONTEXTO"),
      ("bullets", [
        "DIC: units. DBC: blocks. Ambientes/estratos declarados: strata, sem misturar.",
        "parametric responde 'se o modelo estiver certo'; units responde 'entre unidades reais'.",
        "permutation testa hipotese nula; nao produz IC — IC = NA e honestidade, nao falha."])],
 14: [("sec", "O QUE FAZER COM ISSO"),
      ("bullets", [
        "Prefira o intervalo t-inflado com poucas unidades; percentil so com replicacao folgada.",
        "Reporte o metodo de IC junto do intervalo: 'IC95 t-inflado (bootstrap de unidades, B = ...)' .",
        "Cobertura e propriedade do procedimento, medida por simulacao — nao promessa de cada IC."])],
 15: [("sec", "MITIGACAO"),
      ("bullets", [
        "Mais blocos ajudam a estimacao, mas a cobertura simulada nao voltou ao nominal: trate o IC como otimista.",
        "Registre B.failed: refit que falha em silencio enviesa; contado, vira diagnostico.",
        "Planeje o DBC com GF_power() e, se possivel, confirme com cenario de sensibilidade."])],
 16: [("sec", "DESENHO DO ENSAIO HIDROTERMAL"),
      ("bullets", [
        "Cruze niveis de Psi e T: sem cruzamento, limiares se confundem e as guardas avisam.",
        "Faixa estreita de Psi/T extrapola Tb e Psi_b(50): o pacote sinaliza parametro extrapolado.",
        "Variantes oferecidas sao as que os modelos suportam com starts/bounds defensaveis; excluidas tem motivo executado."])],
 17: [("sec", "LEITURA HONESTA"),
      ("bullets", [
        "IC que nao cobre em realizacao unica nao condena o metodo — mas o par Tb x Theta pede cautela e mais replicacao.",
        "Custo importa: bootstrap de modelos normais hidrotermais e caro; B pequeno declarado e melhor que B escondido.",
        "Sem cobertura confirmatoria, nao venda 95% como garantia para Tb/Theta."])],
 18: [("sec", "VIGOR NA DECISAO"),
      ("bullets", [
        "Lote com germinacao alta e vigor baixo pode falhar no estabelecimento: a tabela conjunta mostra os dois.",
        "Uniformidade penaliza plantulas mortas e dispersao: stand desuniforme custa colheita.",
        "Compare vigor com GF_compare() na mesma familia/escala declarada dos demais estimandos."])],
 19: [("sec", "REGRA DE BOLSO"),
      ("bullets", [
        "Heterogeneidade entre unidades manda: sementes a mais nao compensam placas a menos.",
        "Tipo I simulado perto do nominal valida a regra de decisao antes de confiar no poder.",
        "Guarde a grade e a seed: planejamento reproduzivel tambem e metodo."])],
 20: [("sec", "PLANEJANDO A DURACAO"),
      ("bullets", [
        "Estime e esperado (piloto ou literatura) e encerre depois do plato, nao no calendario fixo.",
        "Inspecoes frequentes no inicio capturam velocidade; o fim captura capacidade.",
        "Se a duracao e curta por necessidade, declare P(t_fim) como estimando primario desde o protocolo."])],
 21: [("sec", "ACESSIBILIDADE NA PRATICA"),
      ("bullets", [
        "Alt text carrega valores por celula/estimando: quem nao ve a figura le o mesmo numero.",
        "GF_save_plot() escreve o sidecar .alt.txt ao lado do PNG/PDF/SVG — arquive os dois juntos.",
        "Mais de 8 series: cores deixam de ser Okabe-Ito e o pacote avisa; facete ou filtre."])],
 22: [("sec", "AUDITABILIDADE"),
      ("bullets", [
        "Objeto guarda escolhas, seeds, falhas e motivos: o manuscrito sai do objeto, nao da memoria.",
        "Degradacao graciosa sem motores Suggests: mensagem acionavel, diagnostico continua.",
        "O proximo ensaio nasce do GF_power() sobre o ajuste atual — o fluxo e um ciclo."])],
 23: [("sec", "POSICIONAMENTO"),
      ("bullets", [
        "Prefixo GF_ e titulo proprio evitam colisao com GerminaR/germinationmetrics.",
        "Conferencia contra o ecossistema (Fases 2, 3 e 5) e parte do metodo, nao marketing.",
        "Se um motor amanha cobrir desenho declarado, a camada encolhe — e isso seria progresso."])],
 24: [("sec", "COMO USAR"),
      ("bullets", [
        "Rode o checklist sobre GF_table() + alt texts antes de escrever a secao de metodos.",
        "Cada item nao atendido vira limitacao declarada, nao omissao silenciosa.",
        "Revisor que reproduz e revisor convencido: seed, B e versoes no relato."])],
}

# Referencias cruzadas entre infograficos (bloco "Ver tambem")
SEE_ALSO = {
 1: [3, 11], 2: [3, 13], 3: [2, 13, 19], 4: [1, 10], 5: [6, 12],
 6: [5, 23], 7: [8, 10], 8: [7, 12], 9: [23, 7], 10: [4, 20],
 11: [1, 24], 12: [13, 14], 13: [14, 15], 14: [13, 15], 15: [14, 19],
 16: [17, 23], 17: [16, 15], 18: [5, 12], 19: [20, 3], 20: [19, 10],
 21: [24, 22], 22: [21, 24], 23: [9, 6], 24: [21, 4],
}
