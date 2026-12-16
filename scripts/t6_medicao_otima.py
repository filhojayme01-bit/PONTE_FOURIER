# -*- coding: utf-8 -*-
"""
t6_medicao_otima.py  —  PONTE_FOURIER, T6

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direcao da pesquisa
Elaboracao: com Claude (Anthropic), sob direcao do autor
Data: 01/12/2026

FORMULACAO (aprovada pelo autor antes de rodar)
  Teste numerico pre-registrado da hipotese de que, nos pontos examinados, o arranjo
  natural continua sendo o pior caso quando o atacante usa a medicao OTIMA de erro
  minimo (e nao apenas a PGM).
  Motivacao: ressalva de um revisor humano — o conjunto de 3 estados nao e ciclico
  completo, entao a PGM nao e automaticamente a medicao otima.
  Mesmo se todos os pontos passarem: "PASSOU nos testes realizados; nao e prova e
  nao substitui auditoria."  Este teste NAO corrige nem altera o Lema 1.

MODELO (identico ao MAPA_DA_PROVA_L1.md, secao 1)
  N = 6, omega = e^(2 pi i/6), a in {0,1,2} equiprovaveis,
  w_f = theta_{l(f)}^2 / sum_r theta_{l(r)}^2,  |psi_a> = sum_f sqrt(w_f) omega^(f a) |f>.
  Mesma grade de 27 valores de q da reproducao independente; 15 classes concorrentes.

METODO (piso e teto)
  - PISO: uma medicao construida explicitamente (vetores ortonormais mu_j no espaco
    gerado pelos estados; o complemento e atribuido a qualquer resposta, sem efeito).
    Sua probabilidade de acerto e um limite INFERIOR garantido para a otima.
    A medicao e a da familia "PGM generalizada": mu = Psi D (D G D)^(-1/2), com
    D = diag(d) > 0 escolhido pela condicao de ponto fixo d_j^2 = (sqrt(D G D))_jj
    (iteracao + Newton). D = I da exatamente a PGM.
  - TETO: dualidade de Holevo-Helstrom. Para qualquer Y hermitiana com
    Y >= p_j rho_j (para todo j), vale P_otima <= tr Y. Usamos
    Y = sym(sum_j p_j rho_j Pi_j) + eps*I, com eps o menor deslocamento que torna Y
    viavel (mais uma margem de 1e-90). Isso e um limite SUPERIOR garantido.
  - A otima fica presa em [piso, teto], sem confiar no otimizador.

CRITERIOS (fixados ANTES de rodar; TOL = 1e-80, mpmath com 100 casas)
  S1  Sanidade: piso >= P_PGM - TOL, em todo ponto (a PGM e uma medicao viavel).
      Violacao indica erro numerico ou de implementacao.
  S2  Ponto confirmado: piso(X) > teto(natural) + TOL
      (prova numericamente, naquele ponto, que P_otima(X) > P_otima(natural)).
  S3  Contraexemplo: teto(X) < piso(natural) - TOL
      (prova numericamente, naquele ponto, a inversao).
  S4  Inconclusivo: os intervalos nao se separam. Nao conta como PASSOU nem como FALHA.
  RESULTADO:
    TESTE INVALIDO  se houver qualquer violacao de S1 (acrescimo declarado antes de rodar:
                    o plano aprovado nao dizia o que fazer nesse caso);
    NAO PASSOU      se houver pelo menos um contraexemplo S3;
    PASSOU          se todos os 15 concorrentes em todos os pontos forem confirmados por S2;
    INCONCLUSIVO    se nao houver contraexemplo, mas um ou mais pontos sem separacao.
  Extra (so informativo, nao e criterio): ganho da otima sobre a PGM (piso - P_PGM).

COMO RODAR (da raiz do projeto)
  python scripts\\t6_medicao_otima.py
Saida: resultados\\T6_medicao_otima\\  (tabela_t6.csv, resumo.txt)
"""

import os
import sys
import csv
import time
import itertools
import platform

import mpmath
from mpmath import mp, mpf, matrix, sqrt, log, expjpi, conj, fabs, re, im

mp.dps = 100

LABEL_MULTISET = (0, 1, 1, 2, 2, 3)
NATURAL = (0, 1, 2, 3, 2, 1)

Q_GRADE = ['1e-5', '1e-4', '1e-3', '0.01', '0.05', '0.1', '0.15', '0.2', '0.25', '0.3',
           '0.35', '0.4', '0.45', '0.5', '0.55', '0.6', '0.65', '0.7', '0.75', '0.8',
           '0.85', '0.8765', '0.9', '0.93', '0.95', '0.97', '0.985']

TOL = mpf('1e-80')
MARGEM_DUAL = mpf('1e-90')
TOL_ORTO = mpf('1e-85')
P = mpf(1) / 3                      # prioris iguais


def descreve(e):
    return "%s(%r)" % (type(e).__name__, str(e))


# ---------------------------------------------------------------- modelo
def theta(k, q):
    alvo = (mp.dps + 30) * log(10)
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


def estados(w):
    """Psi (6x3): coluna a = |psi_a> = sum_f sqrt(w_f) omega^(f a) |f>."""
    Psi = matrix(6, 3)
    for f in range(6):
        for a in range(3):
            Psi[f, a] = sqrt(w[f]) * expjpi(mpf(f * a) / 3)
    return Psi


def produtos(Psi):
    """Gp[a][b] = <psi_a|psi_b> (convencao usual; so usada aqui dentro)."""
    Gp = matrix(3, 3)
    for a in range(3):
        for b in range(3):
            Gp[a, b] = sum(conj(Psi[f, a]) * Psi[f, b] for f in range(6))
    return Gp


def representante(lab):
    imagens = []
    for s in range(6):
        imagens.append(tuple(lab[(f - s) % 6] for f in range(6)))
        imagens.append(tuple(lab[(-f - s) % 6] for f in range(6)))
    return min(imagens)


# ---------------------------------------------------------------- medicao (piso)
def raizes_psd(A):
    """Devolve (sqrt(A), sqrt(A)^-1) para A hermitiana positiva definida 3x3."""
    E, Q = mp.eigh(A)
    lam = [re(E[k]) for k in range(3)]
    if min(lam) <= 0:
        raise ValueError("matriz nao positiva definida")
    R = matrix(3, 3)
    Ri = matrix(3, 3)
    for i in range(3):
        for j in range(3):
            R[i, j] = sum(Q[i, k] * sqrt(lam[k]) * conj(Q[j, k]) for k in range(3))
            Ri[i, j] = sum(Q[i, k] / sqrt(lam[k]) * conj(Q[j, k]) for k in range(3))
    return R, Ri


def dgd(Gp, d):
    A = matrix(3, 3)
    for a in range(3):
        for b in range(3):
            A[a, b] = d[a] * Gp[a, b] * d[b]
    return A


def vetores_medicao(Psi, Gp, d):
    """mu = Psi D (D G D)^(-1/2): 3 vetores ortonormais no espaco dos estados."""
    _, Ri = raizes_psd(dgd(Gp, d))
    Mu = matrix(6, 3)
    for f in range(6):
        for j in range(3):
            Mu[f, j] = sum(Psi[f, a] * d[a] * Ri[a, j] for a in range(3))
    return Mu


def acerto(Psi, Mu):
    tot = mpf(0)
    for j in range(3):
        sobre = sum(conj(Mu[f, j]) * Psi[f, j] for f in range(6))
        tot += fabs(sobre) ** 2
    return P * tot


def erro_ortonormal(Mu):
    pior = mpf(0)
    for i in range(3):
        for j in range(3):
            v = sum(conj(Mu[f, i]) * Mu[f, j] for f in range(6))
            alvo = 1 if i == j else 0
            pior = max(pior, fabs(v - alvo))
    return pior


def resolve_d(Gp):
    """Ponto fixo d_j^2 = (sqrt(D G D))_jj: iteracao simples e depois Newton.
    Devolve (d, observacao)."""
    d = [mpf(1)] * 3
    obs = ""
    for _ in range(3000):
        R, _ = raizes_psd(dgd(Gp, d))
        novo = [sqrt(re(R[j, j])) for j in range(3)]
        dif = max(fabs(novo[j] - d[j]) for j in range(3))
        d = novo
        if dif < mpf('1e-25'):
            break

    def F(x0, x1, x2):
        x = [x0, x1, x2]
        R, _ = raizes_psd(dgd(Gp, x))
        return [x[j] ** 2 - re(R[j, j]) for j in range(3)]

    try:
        sol = mp.findroot(F, d, tol=mpf(10) ** (-(mp.dps - 15)))
        cand = [re(sol[j]) for j in range(3)]
        if min(cand) > 0:
            d = cand
        else:
            obs = "newton saiu da regiao d>0; mantida a iteracao"
    except Exception as e:
        obs = "newton falhou: " + descreve(e) + "; mantida a iteracao"
    return d, obs


# ---------------------------------------------------------------- teto (dual)
def teto_dual(Psi, Mu):
    """Y = sym(sum_j p rho_j Pi_j) + eps I, viavel; devolve tr Y."""
    Y = matrix(6, 6)
    for j in range(3):
        sobre = sum(conj(Psi[f, j]) * Mu[f, j] for f in range(6))     # <psi_j|mu_j>
        for r in range(6):
            for s in range(6):
                Y[r, s] += P * Psi[r, j] * sobre * conj(Mu[s, j])
    Yh = matrix(6, 6)
    for r in range(6):
        for s in range(6):
            Yh[r, s] = (Y[r, s] + conj(Y[s, r])) / 2
    eps = mpf(0)
    for j in range(3):
        A = matrix(6, 6)
        for r in range(6):
            for s in range(6):
                A[r, s] = Yh[r, s] - P * Psi[r, j] * conj(Psi[s, j])
        E, _ = mp.eigh(A)
        lmin = min(re(E[k]) for k in range(6))
        eps = max(eps, -lmin)
    eps = eps + MARGEM_DUAL
    traco = sum(re(Yh[r, r]) for r in range(6))
    return traco + 6 * eps


# ---------------------------------------------------------------- principal
def main():
    t0 = time.time()
    raiz = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    pasta = os.path.join(raiz, 'resultados', 'T6_medicao_otima')
    os.makedirs(pasta, exist_ok=True)

    linhas = []

    def log_(txt=""):
        print(txt)
        linhas.append(txt)

    log_("t6_medicao_otima.py — Jayme Rodini Filho (com Claude/Anthropic)")
    log_("Python %s | mpmath %s | dps = %d | TOL = 1e-80" % (platform.python_version(), mpmath.__version__, mp.dps))
    log_("Teste numerico pre-registrado — NAO e prova; nao substitui auditoria.")
    log_("")

    arranjos = sorted(set(itertools.permutations(LABEL_MULTISET)))
    reps = sorted({representante(l) for l in arranjos})
    concorrentes = [r for r in reps if r != NATURAL]
    log_("Classes: %d (concorrentes: %d)" % (len(reps), len(concorrentes)))

    linhas_csv = []
    s1_falhas, s3_lista, s4_lista, anomalias = [], [], [], []
    n_s2 = 0
    pior_largura = mpf(0)
    maior_ganho = (mpf(0), None, None)

    for qs in Q_GRADE:
        q = mpf(qs)
        th = {k: theta(k, q) for k in range(4)}
        dados = {}
        for rep in reps:
            Psi = estados(pesos(rep, th))
            Gp = produtos(Psi)
            try:
                Mu_pgm = vetores_medicao(Psi, Gp, [mpf(1)] * 3)
                P_pgm = acerto(Psi, Mu_pgm)
                d, obs = resolve_d(Gp)
                Mu = vetores_medicao(Psi, Gp, d)
                eo = erro_ortonormal(Mu)
                if eo > TOL_ORTO:
                    raise ValueError("medicao nao ortonormal (erro %s)" % mpmath.nstr(eo, 3))
                piso = acerto(Psi, Mu)
                teto = teto_dual(Psi, Mu)
            except Exception as e:
                anomalias.append("q=%s %s: %s" % (qs, rep, descreve(e)))
                dados[rep] = None
                continue
            if obs:
                anomalias.append("q=%s %s: %s" % (qs, rep, obs))
            if not piso >= P_pgm - TOL:
                s1_falhas.append("q=%s %s: piso=%s < P_PGM=%s"
                                 % (qs, rep, mpmath.nstr(piso, 20), mpmath.nstr(P_pgm, 20)))
            pior_largura = max(pior_largura, teto - piso)
            ganho = piso - P_pgm
            if ganho > maior_ganho[0]:
                maior_ganho = (ganho, rep, qs)
            dados[rep] = (piso, teto, P_pgm, ganho)

        nat = dados.get(NATURAL)
        for rep in concorrentes:
            X = dados.get(rep)
            if X is None or nat is None:
                status = "S4"
                s4_lista.append("q=%s %s: sem calculo (ver anomalias)" % (qs, rep))
            elif X[0] > nat[1] + TOL:
                status = "S2"
                n_s2 += 1
            elif X[1] < nat[0] - TOL:
                status = "S3"
                s3_lista.append("q=%s %s: teto(X)=%s < piso(nat)=%s"
                                % (qs, rep, mpmath.nstr(X[1], 25), mpmath.nstr(nat[0], 25)))
            else:
                status = "S4"
                s4_lista.append("q=%s %s: intervalos nao se separam" % (qs, rep))
            if X is not None and nat is not None:
                linhas_csv.append([''.join(map(str, rep)), qs,
                                   mpmath.nstr(X[0], 40), mpmath.nstr(X[1], 40),
                                   mpmath.nstr(nat[0], 40), mpmath.nstr(nat[1], 40),
                                   mpmath.nstr(X[0] - nat[1], 25),
                                   mpmath.nstr(X[2], 40), mpmath.nstr(X[3], 15), status])
        log_("  q = %-7s feito (%.0f s)" % (qs, time.time() - t0))

    total = len(concorrentes) * len(Q_GRADE)
    log_("")
    log_("S1 (sanidade, piso >= P_PGM): violacoes = %d" % len(s1_falhas))
    log_("S2 (confirmados): %d de %d" % (n_s2, total))
    log_("S3 (contraexemplos): %d" % len(s3_lista))
    log_("S4 (inconclusivos): %d" % len(s4_lista))
    log_("Maior largura teto - piso (qualquer classe, qualquer q): %s" % mpmath.nstr(pior_largura, 3))
    log_("Extra (informativo): maior ganho da otima sobre a PGM = %s (classe %s, q = %s)"
         % (mpmath.nstr(maior_ganho[0], 6), maior_ganho[1], maior_ganho[2]))

    for titulo, lista in (("VIOLACOES DE S1", s1_falhas),
                          ("CONTRAEXEMPLOS S3", s3_lista),
                          ("INCONCLUSIVOS S4", s4_lista),
                          ("ANOMALIAS (aviso)", anomalias)):
        if lista:
            log_("")
            log_("%s (%d):" % (titulo, len(lista)))
            for e in lista[:25]:
                log_("    " + e)
            if len(lista) > 25:
                log_("    ... e mais %d" % (len(lista) - 25))

    with open(os.path.join(pasta, 'tabela_t6.csv'), 'w', newline='', encoding='utf-8') as fh:
        wcsv = csv.writer(fh)
        wcsv.writerow(['classe', 'q', 'piso_X', 'teto_X', 'piso_nat', 'teto_nat',
                       'piso_X_menos_teto_nat', 'P_PGM_X', 'ganho_otima_sobre_PGM_X', 'status'])
        wcsv.writerows(linhas_csv)

    log_("")
    log_("Tempo total: %.0f s" % (time.time() - t0))
    if s1_falhas:
        final = "RESULTADO: TESTE INVALIDO (violacao de S1 — erro numerico ou de implementacao)"
    elif s3_lista:
        final = "RESULTADO: NAO PASSOU (%d contraexemplo(s) S3)" % len(s3_lista)
    elif n_s2 == total:
        final = "RESULTADO: PASSOU nos testes realizados (%d/%d pontos S2) — nao e prova e nao substitui auditoria" % (n_s2, total)
    else:
        final = "RESULTADO: INCONCLUSIVO (%d/%d confirmados, %d sem separacao, 0 contraexemplos)" % (n_s2, total, len(s4_lista))
    log_(final)

    with open(os.path.join(pasta, 'resumo.txt'), 'w', encoding='utf-8') as fh:
        fh.write("\n".join(linhas) + "\n")
    print("Arquivos em: %s" % pasta)
    return 0


if __name__ == '__main__':
    sys.exit(main())
