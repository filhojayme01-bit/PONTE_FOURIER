# -*- coding: utf-8 -*-
"""
L1_reproducao_independente_v2.py  —  PONTE_FOURIER, Lema 1 (d=3, N=6, 1 copia, gaussiana, PGM)

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direcao da pesquisa
Elaboracao: com Claude (Anthropic), sob direcao do autor
Data: 01/12/2026

OBJETIVO
  Reproducao NUMERICA independente do Lema 1, escrita a partir da DEFINICAO do modelo
  (MAPA_DA_PROVA_L1.md, secao 1), sem importar nem copiar nada dos scripts da prova.
  Os scripts da prova ficam congelados; este script nao os le.

HISTORICO
  v1 (L1_reproducao_independente.py): NAO PASSOU (R2, R3) por criterio fixado.
     Causa diagnosticada: mpmath.sqrtm NoConvergence em q <= 1e-4 (G quase singular)
     e R2 acoplado aos erros do R3 no proprio script. v1 fica registrada no Git como esta.
  v2 (este arquivo), MUDANCAS DECLARADAS, decididas pelo autor ANTES de rodar:
     (1) o caminho mpmath.sqrtm deixa de reprovar: vira so DIAGNOSTICO (informado);
     (2) no lugar dele, TESTE DIRETO DA DEFINICAO da raiz positiva: para cada S obtido,
         S*S = G, S hermitiana e S positiva definida (criterio de Sylvester: menores
         principais lideres > 0). Por unicidade da raiz positiva, isso identifica S;
     (3) R2 calculado separado do R3 (so erros do caminho espectral afetam o R2);
     (4) erros passam a mostrar o TIPO da excecao e o caminho que falhou.
  Grade de q, precisao (80 casas), tolerancias e criterios R1, R2, R4, R5: IGUAIS a v1.

LIMITE HONESTO
  Isto e CONFERENCIA NUMERICA em pontos de uma grade (mpmath, 80 casas), NAO e
  certificado. Nao prova nada entre os pontos. A independencia e parcial: o codigo
  foi escrito pelo mesmo assistente que ajudou a construir a cadeia original,
  embora a partir so do mapa. Nao substitui auditoria humana.

CRITERIOS (fixados ANTES de rodar)
  R1  180 arranjos; 16 classes de D6; tamanhos: 2 de 6 e 14 de 12;
      representantes incluem (0,1,2,3,2,1), (0,2,1,3,1,2), (0,1,2,2,3,1), (0,1,1,2,3,2).
  R2  P_acerto constante dentro de cada classe (diferenca < 1e-60) em todo q da grade.
  R3  Nos 16 representantes e em todo q da grade:
      (a) espectral e Cayley-Hamilton concordam (maior diferenca entre entradas < 1e-50);
      (b) para cada um dos dois: |S*S - G| < 1e-50, |S - S^H| < 1e-50 e os 3 menores
          principais lideres de S sao reais e > 0;
      (c) a quartica F tem EXATAMENTE uma raiz real > sqrt(3) (confere a secao 4.2).
      mpmath.sqrtm: so diagnostico (quantas vezes nao convergiu; diferenca onde convergiu).
  R4  g_X(q) = P_X - P_nat > 0 para as 15 classes em todos os q da grade.
  R5  Assintotica do mapa:
      (a) classe (0,1,2,2,3,1): g/q^7 em q=1e-4 a menos de 1% de 2/9;
      (b) outras 14: g/q em q=1e-5 a menos de 0,1% de algum (2/9)(sqrt(R)-4), R em {20,25,26,29,36};
      (c) 15 classes: g/(c2 p^2) em q=0,985 a menos de 0,1% de 1,
          com c2 = (2/27)(|U2|^2+|U3|^2), U_k = sum_f cos(pi*l(f)/3) w^(f k),
          p = exp(pi^2/(36 ln q)).
  RESULTADO: PASSOU se R1..R5 passam; senao NAO PASSOU (com o motivo).

COMO RODAR (da raiz do projeto)
  python scripts\\L1_reproducao_independente_v2.py
Saida: resultados\\L1_reproducao_independente_v2\\  (tabela_g.csv, resumo.txt)
"""

import os
import sys
import csv
import time
import itertools
import platform

import mpmath
from mpmath import mp, mpf, matrix, sqrt, exp, log, pi, expjpi, cos, conj, fabs, re, im

mp.dps = 80

LABEL_MULTISET = (0, 1, 1, 2, 2, 3)
NATURAL = (0, 1, 2, 3, 2, 1)
DOMINANTE = (0, 1, 2, 2, 3, 1)
REPS_ESPERADOS = [(0, 1, 2, 3, 2, 1), (0, 2, 1, 3, 1, 2), (0, 1, 2, 2, 3, 1), (0, 1, 1, 2, 3, 2)]

Q_GRADE = ['1e-5', '1e-4', '1e-3', '0.01', '0.05', '0.1', '0.15', '0.2', '0.25', '0.3',
           '0.35', '0.4', '0.45', '0.5', '0.55', '0.6', '0.65', '0.7', '0.75', '0.8',
           '0.85', '0.8765', '0.9', '0.93', '0.95', '0.97', '0.985']

TOL_R2 = mpf('1e-60')
TOL_R3 = mpf('1e-50')
TOL_IMAG = mpf('1e-60')


def descreve(e):
    return "%s(%r)" % (type(e).__name__, str(e))


# ---------------------------------------------------------------- modelo
def theta(k, q):
    """theta_k(q) = sum_{m in Z} q^((k+6m)^2), soma direta truncada abaixo da precisao."""
    alvo = (mp.dps + 30) * log(10)          # queremos q^(n^2) < 10^-(dps+30)
    nmax = sqrt(alvo / (-log(q)))
    M = int(nmax / 6) + 2
    s = mpf(0)
    for m in range(-M, M + 1):
        n = k + 6 * m
        s += q ** (n * n)
    return s


def pesos(lab, th):
    t2 = [th[l] ** 2 for l in lab]
    S = sum(t2)
    return [x / S for x in t2]


def gram(w):
    """G[a][b] = <psi_b|psi_a> = sum_f w_f * omega^(f(a-b)), omega = e^(2 pi i/6)."""
    G = matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a, b] = sum(w[f] * expjpi(mpf(f * (a - b)) / 3) for f in range(6))
    return G


# ---------------------------------------------------------------- dois caminhos para sqrt(G)
def raiz_espectral(G):
    E, Q = mp.eigh(G)
    lam = [re(E[k]) for k in range(3)]
    if min(lam) <= 0:
        raise ValueError("autovalor nao positivo: %s" % [mpmath.nstr(x, 10) for x in lam])
    S = matrix(3, 3)
    for i in range(3):
        for j in range(3):
            S[i, j] = sum(Q[i, k] * sqrt(lam[k]) * conj(Q[j, k]) for k in range(3))
    return S


def raiz_cayley_hamilton(G):
    """sqrt(G) = (e1 G + e3 I)(G + e2 I)^-1, e1 = unica raiz de F em (sqrt3, inf).
    Devolve (S, numero de raizes reais de F acima de sqrt(3))."""
    s2c = (G[0, 0] * G[1, 1] - G[0, 1] * G[1, 0]
           + G[0, 0] * G[2, 2] - G[0, 2] * G[2, 0]
           + G[1, 1] * G[2, 2] - G[1, 2] * G[2, 1])
    detc = mp.det(G)
    if fabs(im(s2c)) > TOL_IMAG or fabs(im(detc)) > TOL_IMAG:
        raise ValueError("sigma2 ou det com parte imaginaria")
    s2, det = re(s2c), re(detc)
    e3 = sqrt(det)
    # F(y) = (y^2-3)^2/4 - 2 e3 y - s2 = y^4/4 - 3y^2/2 - 2 e3 y + (9/4 - s2)
    raizes = mp.polyroots([mpf(1) / 4, 0, mpf(-3) / 2, -2 * e3, mpf(9) / 4 - s2],
                          maxsteps=500, extraprec=400)
    reais = [re(r) for r in raizes if fabs(im(r)) < mpf('1e-40')]
    acima = [r for r in reais if r > sqrt(3)]
    if len(acima) != 1:
        return None, len(acima)
    e1 = acima[0]
    e2 = (e1 ** 2 - 3) / 2
    I = mp.eye(3)
    S = (e1 * G + e3 * I) * mp.inverse(G + e2 * I)
    return S, 1


# ---------------------------------------------------------------- teste da definicao
def teste_definicao(S, G):
    """Devolve (erro_quadrado, erro_hermitiana, menores_ok).
    S e a raiz positiva de G  <=>  S*S = G, S = S^H e S positiva definida."""
    SS = S * S
    erro_q = max(fabs(SS[i, j] - G[i, j]) for i in range(3) for j in range(3))
    erro_h = max(fabs(S[i, j] - conj(S[j, i])) for i in range(3) for j in range(3))
    m1 = S[0, 0]
    m2 = S[0, 0] * S[1, 1] - S[0, 1] * S[1, 0]
    m3 = mp.det(S)
    menores_ok = all(fabs(im(m)) < TOL_IMAG and re(m) > 0 for m in (m1, m2, m3))
    return erro_q, erro_h, menores_ok


def p_acerto(S):
    tot = mpf(0)
    for i in range(3):
        if fabs(im(S[i, i])) > TOL_IMAG:
            raise ValueError("diagonal de sqrt(G) com parte imaginaria")
        tot += re(S[i, i]) ** 2
    return tot / 3


def max_dif(A, B):
    return max(fabs(A[i, j] - B[i, j]) for i in range(3) for j in range(3))


# ---------------------------------------------------------------- classes de D6
def representante(lab):
    imagens = []
    for s in range(6):
        imagens.append(tuple(lab[(f - s) % 6] for f in range(6)))
        imagens.append(tuple(lab[(-f - s) % 6] for f in range(6)))
    return min(imagens)


# ---------------------------------------------------------------- c2 da ponta fraca
def c2_mapa(lab):
    U = {}
    for k in (2, 3):
        U[k] = sum(cos(pi * mpf(lab[f]) / 3) * expjpi(mpf(2 * f * k) / 6) for f in range(6))
    return mpf(2) / 27 * (fabs(U[2]) ** 2 + fabs(U[3]) ** 2)


# ---------------------------------------------------------------- principal
def main():
    t0 = time.time()
    raiz = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    pasta = os.path.join(raiz, 'resultados', 'L1_reproducao_independente_v2')
    os.makedirs(pasta, exist_ok=True)

    linhas = []

    def log_(txt=""):
        print(txt)
        linhas.append(txt)

    log_("L1_reproducao_independente_v2.py — Jayme Rodini Filho (com Claude/Anthropic)")
    log_("Python %s | mpmath %s | dps = %d" % (platform.python_version(), mpmath.__version__, mp.dps))
    log_("CONFERENCIA NUMERICA em grade — NAO e certificado; nao substitui auditoria humana.")
    log_("")

    falhas = []

    # ---- R1: arranjos e classes
    arranjos = sorted(set(itertools.permutations(LABEL_MULTISET)))
    classes = {}
    for lab in arranjos:
        classes.setdefault(representante(lab), []).append(lab)
    tamanhos = sorted(len(v) for v in classes.values())
    r1_ok = (len(arranjos) == 180 and len(classes) == 16
             and tamanhos == [6, 6] + [12] * 14
             and all(r in classes for r in REPS_ESPERADOS)
             and len(classes[NATURAL]) == 6)
    log_("R1: %d arranjos, %d classes, tamanhos %s -> %s"
         % (len(arranjos), len(classes), tamanhos, "OK" if r1_ok else "FALHA"))
    if not r1_ok:
        falhas.append("R1")
    reps = sorted(classes.keys())
    concorrentes = [r for r in reps if r != NATURAL]

    # ---- acumuladores
    g_tab = {}
    pior_r2 = mpf(0)
    erros_esp = []             # afetam R2 e R3
    erros_r3 = []              # afetam so R3
    pior_esp_ch = mpf(0)
    pior_quadrado = mpf(0)
    pior_hermit = mpf(0)
    menores_falhos = []
    raiz_F_falhos = []
    sqrtm_nao_conv = []
    sqrtm_pior = mpf(0)
    sqrtm_ok = 0

    for qs in Q_GRADE:
        q = mpf(qs)
        th = {k: theta(k, q) for k in range(4)}
        P_de = {}
        # caminho espectral para os 180 arranjos (base do R2, R4, R5)
        for lab in arranjos:
            G = gram(pesos(lab, th))
            try:
                S = raiz_espectral(G)
                P_de[lab] = p_acerto(S)
            except Exception as e:
                erros_esp.append("q=%s %s espectral: %s" % (qs, lab, descreve(e)))
        # R2 (desacoplado do R3)
        for rep, membros in classes.items():
            vals = [P_de[m] for m in membros if m in P_de]
            if len(vals) == len(membros):
                pior_r2 = max(pior_r2, max(vals) - min(vals))
        # R3 nos 16 representantes
        for rep in reps:
            G = gram(pesos(rep, th))
            try:
                S_e = raiz_espectral(G)
            except Exception as e:
                erros_r3.append("q=%s %s espectral: %s" % (qs, rep, descreve(e)))
                continue
            try:
                S_c, n_acima = raiz_cayley_hamilton(G)
            except Exception as e:
                erros_r3.append("q=%s %s cayley-hamilton: %s" % (qs, rep, descreve(e)))
                continue
            if S_c is None:
                raiz_F_falhos.append("q=%s %s: F tem %d raizes reais > sqrt(3)" % (qs, rep, n_acima))
                continue
            pior_esp_ch = max(pior_esp_ch, max_dif(S_e, S_c))
            for nome, S in (("espectral", S_e), ("cayley-hamilton", S_c)):
                eq, eh, mok = teste_definicao(S, G)
                pior_quadrado = max(pior_quadrado, eq)
                pior_hermit = max(pior_hermit, eh)
                if not mok:
                    menores_falhos.append("q=%s %s %s" % (qs, rep, nome))
            # diagnostico: mpmath.sqrtm (nao reprova)
            try:
                S_m = mp.sqrtm(G)
                sqrtm_pior = max(sqrtm_pior, max_dif(S_e, S_m))
                sqrtm_ok += 1
            except Exception as e:
                sqrtm_nao_conv.append("q=%s %s: %s" % (qs, rep, descreve(e)))
        # g por classe
        if NATURAL in P_de:
            for rep in concorrentes:
                if rep in P_de:
                    g_tab[(rep, qs)] = P_de[rep] - P_de[NATURAL]
        log_("  q = %-7s feito (%.0f s)" % (qs, time.time() - t0))

    # ---- R2
    log_("")
    r2_ok = pior_r2 < TOL_R2 and not erros_esp
    log_("R2: maior diferenca de P dentro de uma classe = %s; erros no caminho espectral: %d -> %s"
         % (mpmath.nstr(pior_r2, 3), len(erros_esp), "OK" if r2_ok else "FALHA"))
    if not r2_ok:
        falhas.append("R2")

    # ---- R3
    total_r3 = len(reps) * len(Q_GRADE)
    r3a = pior_esp_ch < TOL_R3
    r3b = pior_quadrado < TOL_R3 and pior_hermit < TOL_R3 and not menores_falhos
    r3c = not raiz_F_falhos
    r3_ok = r3a and r3b and r3c and not erros_r3 and not erros_esp
    log_("R3 (a) espectral x Cayley-Hamilton: maior diferenca = %s -> %s"
         % (mpmath.nstr(pior_esp_ch, 3), "OK" if r3a else "FALHA"))
    log_("R3 (b) definicao: |S*S-G| max = %s; |S-S^H| max = %s; menores lideres falhos = %d -> %s"
         % (mpmath.nstr(pior_quadrado, 3), mpmath.nstr(pior_hermit, 3), len(menores_falhos),
            "OK" if r3b else "FALHA"))
    log_("R3 (c) F com exatamente 1 raiz > sqrt(3): falhas = %d de %d -> %s"
         % (len(raiz_F_falhos), total_r3, "OK" if r3c else "FALHA"))
    log_("R3: erros de execucao = %d -> %s" % (len(erros_r3), "OK" if r3_ok else "FALHA"))
    if not r3_ok:
        falhas.append("R3")
    log_("    diagnostico mpmath.sqrtm (nao reprova): convergiu em %d de %d; nao convergiu em %d; "
         "maior diferenca onde convergiu = %s"
         % (sqrtm_ok, total_r3, len(sqrtm_nao_conv), mpmath.nstr(sqrtm_pior, 3)))

    # ---- R4
    negativos = [(rep, qs, g) for (rep, qs), g in g_tab.items() if not g > 0]
    completo = len(g_tab) == len(concorrentes) * len(Q_GRADE)
    r4_ok = completo and not negativos
    log_("R4: %d valores de g calculados (esperado %d); g <= 0 em %d -> %s"
         % (len(g_tab), len(concorrentes) * len(Q_GRADE), len(negativos), "OK" if r4_ok else "FALHA"))
    for rep, qs, g in negativos[:10]:
        log_("    g <= 0: classe %s, q = %s, g = %s" % (rep, qs, mpmath.nstr(g, 10)))
    if not r4_ok:
        falhas.append("R4")

    # ---- R5
    r5_ok = True
    log_("")
    log_("R5 (a) classe dominante %s:" % (DOMINANTE,))
    g = g_tab.get((DOMINANTE, '1e-4'))
    if g is None:
        r5_ok = False
        log_("    sem valor")
    else:
        razao = g / mpf('1e-4') ** 7 / (mpf(2) / 9)
        ok = fabs(razao - 1) < mpf('0.01')
        r5_ok &= bool(ok)
        log_("    (g/q^7)/(2/9) em q=1e-4 = %s -> %s" % (mpmath.nstr(razao, 12), "OK" if ok else "FALHA"))

    log_("R5 (b) outras 14 classes, g/q em q=1e-5 comparado com (2/9)(sqrt(R)-4):")
    alvos = {R: mpf(2) / 9 * (sqrt(R) - 4) for R in (20, 25, 26, 29, 36)}
    for rep in concorrentes:
        if rep == DOMINANTE:
            continue
        g = g_tab.get((rep, '1e-5'))
        if g is None:
            r5_ok = False
            log_("    %s: sem valor" % (rep,))
            continue
        v = g / mpf('1e-5')
        Rbest = min(alvos, key=lambda R: fabs(v / alvos[R] - 1))
        erro = fabs(v / alvos[Rbest] - 1)
        ok = erro < mpf('0.001')
        r5_ok &= bool(ok)
        log_("    %s: g/q = %s  ~ R = %d (erro rel. %s) -> %s"
             % (rep, mpmath.nstr(v, 10), Rbest, mpmath.nstr(erro, 3), "OK" if ok else "FALHA"))

    log_("R5 (c) ponta fraca, g/(c2 p^2) em q=0,985:")
    qf = mpf('0.985')
    pf = exp(pi ** 2 / (36 * log(qf)))
    log_("    p = %s" % mpmath.nstr(pf, 6))
    for rep in concorrentes:
        g = g_tab.get((rep, '0.985'))
        c2 = c2_mapa(rep)
        if g is None or not c2 > 0:
            r5_ok = False
            log_("    %s: sem valor ou c2 = 0" % (rep,))
            continue
        razao = g / (c2 * pf ** 2)
        ok = fabs(razao - 1) < mpf('0.001')
        r5_ok &= bool(ok)
        log_("    %s: c2 = %s, razao = %s -> %s"
             % (rep, mpmath.nstr(c2, 8), mpmath.nstr(razao, 10), "OK" if ok else "FALHA"))
    log_("R5: %s" % ("OK" if r5_ok else "FALHA"))
    if not r5_ok:
        falhas.append("R5")

    # ---- menores margens no trecho do meio (para comparar com o M1 original)
    log_("")
    log_("Menor g por classe no trecho do meio da grade (q de 0,2 a 0,8765) — so para comparacao:")
    meio = [qs for qs in Q_GRADE if mpf('0.2') <= mpf(qs) <= mpf('0.8765')]
    for rep in concorrentes:
        vals = [(g_tab[(rep, qs)], qs) for qs in meio if (rep, qs) in g_tab]
        if vals:
            gmin, qmin = min(vals)
            log_("    %s: min g = %s em q = %s" % (rep, mpmath.nstr(gmin, 8), qmin))

    # ---- listas de problemas
    for titulo, lista in (("ERROS no caminho espectral", erros_esp),
                          ("ERROS de execucao no R3", erros_r3),
                          ("F sem exatamente 1 raiz > sqrt(3)", raiz_F_falhos),
                          ("Menores lideres nao positivos", menores_falhos),
                          ("Diagnostico: mpmath.sqrtm nao convergiu (nao reprova)", sqrtm_nao_conv)):
        if lista:
            log_("")
            log_("%s (%d):" % (titulo, len(lista)))
            for e in lista[:20]:
                log_("    " + e)
            if len(lista) > 20:
                log_("    ... e mais %d" % (len(lista) - 20))

    # ---- arquivos
    with open(os.path.join(pasta, 'tabela_g.csv'), 'w', newline='', encoding='utf-8') as fh:
        wcsv = csv.writer(fh)
        wcsv.writerow(['classe', 'q', 'g'])
        for rep in concorrentes:
            for qs in Q_GRADE:
                if (rep, qs) in g_tab:
                    wcsv.writerow([''.join(map(str, rep)), qs, mpmath.nstr(g_tab[(rep, qs)], 30)])

    log_("")
    log_("Tempo total: %.0f s" % (time.time() - t0))
    if falhas:
        final = "RESULTADO: NAO PASSOU (%s)" % ", ".join(falhas)
    else:
        final = "RESULTADO: PASSOU (R1-R5) — conferencia numerica em grade, nao e certificado"
    log_(final)

    with open(os.path.join(pasta, 'resumo.txt'), 'w', encoding='utf-8') as fh:
        fh.write("\n".join(linhas) + "\n")
    print("Arquivos em: %s" % pasta)
    return 0 if not falhas else 1


if __name__ == '__main__':
    sys.exit(main())
