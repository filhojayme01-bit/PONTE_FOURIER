# -*- coding: utf-8 -*-
"""
t6b_medicao_otima_q_pequeno.py  —  PONTE_FOURIER, T6b

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direcao da pesquisa
Elaboracao: com Claude (Anthropic), sob direcao do autor
Data: 01/12/2026

POR QUE EXISTE
  O T6 (t6_medicao_otima.py) deu INCONCLUSIVO: 400/405 pontos S2, 0 contraexemplos,
  5 pontos S4, todos em q = 1e-5 e 1e-4. Causa diagnosticada: o ajuste da medicao
  (iteracao de ponto fixo + mpmath.findroot) nao convergiu nesses q (G quase singular);
  piso e teto continuaram validos, mas largos. O T6 fica registrado como esta.
  O T6b e um teste NOVO (decisao do autor: opcao B), so para esses valores de q.

O QUE MUDA EM RELACAO AO T6 (declarado antes de rodar)
  - Ajuste da medicao: Newton amortecido proprio, nas variaveis x_j = ln d_j, partindo
    de d = (1,1,1) (a PGM), Jacobiana por diferenca central (passo 1e-30), busca de
    passo que exige queda do residuo. Para quando o residuo < 1e-90.
    TRANSPARENCIA: antes de escrever este script, o metodo foi experimentado em
    6 casos (3 classes x q = 1e-5 e 1e-4) para confirmar que converge; os criterios
    abaixo sao os MESMOS do T6 e nao foram ajustados a partir desse experimento.
  - Grade: q = 1e-5 e 1e-4 (as 15 classes concorrentes em cada uma = 30 pontos),
    mais q = 1e-3 como CONTROLE (ponto em que o T6 convergiu com piso = teto).
  - Todo o resto e igual ao T6: modelo, 100 casas, TOL = 1e-80, margem dual 1e-90,
    piso (medicao explicita) e teto (dual de Holevo-Helstrom).

CRITERIOS (iguais ao T6, mais um controle; fixados ANTES de rodar)
  S1  Sanidade: piso >= P_PGM - TOL, em todo ponto.
  S2  Ponto confirmado: piso(X) > teto(natural) + TOL.
  S3  Contraexemplo: teto(X) < piso(natural) - TOL.
  S4  Inconclusivo: os intervalos nao se separam.
  C1  Controle em q = 1e-3: o piso do novo metodo e o piso do metodo do T6 concordam
      (diferenca < 1e-60) nas 16 classes, e os 15 pontos de q = 1e-3 dao S2.
      (Confere que o metodo novo reproduz o T6 onde o T6 ja tinha convergido.)
  RESULTADO:
    TESTE INVALIDO  se houver violacao de S1 ou falha do controle C1;
    NAO PASSOU      se houver pelo menos um contraexemplo S3;
    PASSOU          se os 30 pontos de q = 1e-5 e 1e-4 forem S2;
    INCONCLUSIVO    se nao houver contraexemplo, mas houver ponto sem separacao.
  Mesmo se passar: "PASSOU nos testes realizados; nao e prova e nao substitui auditoria."
  Combinado com o T6 (400 pontos S2 em q >= 1e-3), um PASSOU aqui cobre os 405 pontos
  da grade; isso deve ser registrado como "T6 + T6b", sem reescrever o T6.

COMO RODAR (da raiz do projeto)
  python scripts\\t6b_medicao_otima_q_pequeno.py
Saida: resultados\\T6b_medicao_otima_q_pequeno\\  (tabela_t6b.csv, resumo.txt)
"""

import os
import sys
import csv
import time
import itertools
import platform

import mpmath
from mpmath import mp, mpf, matrix, sqrt, log, exp, expjpi, conj, fabs, re, im

mp.dps = 100

LABEL_MULTISET = (0, 1, 1, 2, 2, 3)
NATURAL = (0, 1, 2, 3, 2, 1)

Q_GRADE = ['1e-5', '1e-4']          # pontos do teste
Q_CONTROLE = '1e-3'                  # controle C1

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


def resolve_d_t6(Gp):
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


def _F_log(Gp, x):
    d = [exp(v) for v in x]
    R, _ = raizes_psd(dgd(Gp, d))
    return [log(d[j] ** 2) - log(re(R[j, j])) for j in range(3)]


def resolve_d_newton(Gp):
    """Newton amortecido em x = ln d, partindo da PGM (d = 1).
    Devolve (d, residuo_final, iteracoes, observacao)."""
    x = [mpf(0)] * 3
    h = mpf(10) ** (-30)
    alvo = mpf(10) ** (-90)
    f = _F_log(Gp, x)
    nf = max(fabs(v) for v in f)
    for it in range(200):
        if nf < alvo:
            return [exp(v) for v in x], nf, it, ""
        J = matrix(3, 3)
        for k in range(3):
            xp = list(x)
            xm = list(x)
            xp[k] += h
            xm[k] -= h
            fp = _F_log(Gp, xp)
            fm = _F_log(Gp, xm)
            for i in range(3):
                J[i, k] = (fp[i] - fm[i]) / (2 * h)
        dx = mp.lu_solve(J, matrix([-v for v in f]))
        t = mpf(1)
        while True:
            xn = [x[i] + t * dx[i] for i in range(3)]
            try:
                fn = _F_log(Gp, xn)
                nfn = max(fabs(v) for v in fn)
                if nfn < nf:
                    break
            except Exception:
                pass
            t /= 2
            if t < mpf(10) ** (-20):
                return ([exp(v) for v in x], nf, it,
                        "newton parou sem reduzir o residuo (residuo %s)" % mpmath.nstr(nf, 3))
        x, f, nf = xn, fn, nfn
    return ([exp(v) for v in x], nf, 200,
            "newton atingiu 200 iteracoes (residuo %s)" % mpmath.nstr(nf, 3))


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
def calcula_ponto(rep, th, metodo):
    """Devolve (piso, teto, P_pgm, ganho, observacao) para uma classe num q."""
    Psi = estados(pesos(rep, th))
    Gp = produtos(Psi)
    Mu_pgm = vetores_medicao(Psi, Gp, [mpf(1)] * 3)
    P_pgm = acerto(Psi, Mu_pgm)
    if metodo == "novo":
        d, res, it, obs = resolve_d_newton(Gp)
    else:
        d, obs = resolve_d_t6(Gp)
    Mu = vetores_medicao(Psi, Gp, d)
    eo = erro_ortonormal(Mu)
    if eo > TOL_ORTO:
        raise ValueError("medicao nao ortonormal (erro %s)" % mpmath.nstr(eo, 3))
    piso = acerto(Psi, Mu)
    teto = teto_dual(Psi, Mu)
    return piso, teto, P_pgm, piso - P_pgm, obs


def main():
    t0 = time.time()
    raiz = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    pasta = os.path.join(raiz, 'resultados', 'T6b_medicao_otima_q_pequeno')
    os.makedirs(pasta, exist_ok=True)

    linhas = []

    def log_(txt=""):
        print(txt)
        linhas.append(txt)

    log_("t6b_medicao_otima_q_pequeno.py — Jayme Rodini Filho (com Claude/Anthropic)")
    log_("Python %s | mpmath %s | dps = %d | TOL = 1e-80" % (platform.python_version(), mpmath.__version__, mp.dps))
    log_("Teste numerico pre-registrado — NAO e prova; nao substitui auditoria.")
    log_("")

    arranjos = sorted(set(itertools.permutations(LABEL_MULTISET)))
    reps = sorted({representante(l) for l in arranjos})
    concorrentes = [r for r in reps if r != NATURAL]
    log_("Classes: %d (concorrentes: %d)" % (len(reps), len(concorrentes)))

    s1_falhas, s3_lista, s4_lista, anomalias = [], [], [], []
    linhas_csv = []

    # ---- controle C1 em q = 1e-3
    log_("")
    log_("Controle C1 em q = %s (metodo novo x metodo do T6):" % Q_CONTROLE)
    q = mpf(Q_CONTROLE)
    th = {k: theta(k, q) for k in range(4)}
    c1_ok = True
    pior_dif = mpf(0)
    dados_c = {}
    for rep in reps:
        try:
            novo = calcula_ponto(rep, th, "novo")
            velho = calcula_ponto(rep, th, "t6")
        except Exception as e:
            c1_ok = False
            anomalias.append("controle q=%s %s: %s" % (Q_CONTROLE, rep, descreve(e)))
            continue
        if novo[4]:
            anomalias.append("controle q=%s %s: %s" % (Q_CONTROLE, rep, novo[4]))
        pior_dif = max(pior_dif, fabs(novo[0] - velho[0]))
        dados_c[rep] = novo
    if pior_dif >= mpf('1e-60'):
        c1_ok = False
    nat = dados_c.get(NATURAL)
    n_s2_c = 0
    for rep in concorrentes:
        X = dados_c.get(rep)
        if X is not None and nat is not None and X[0] > nat[1] + TOL:
            n_s2_c += 1
    if n_s2_c != len(concorrentes):
        c1_ok = False
    log_("    maior diferenca de piso (novo x T6) = %s; pontos S2 = %d de %d -> %s"
         % (mpmath.nstr(pior_dif, 3), n_s2_c, len(concorrentes), "OK" if c1_ok else "FALHA"))
    log_("  controle feito (%.0f s)" % (time.time() - t0))

    # ---- teste em q = 1e-5 e 1e-4
    n_s2 = 0
    pior_largura = mpf(0)
    for qs in Q_GRADE:
        q = mpf(qs)
        th = {k: theta(k, q) for k in range(4)}
        dados = {}
        for rep in reps:
            try:
                piso, teto, P_pgm, ganho, obs = calcula_ponto(rep, th, "novo")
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
    log_("C1 (controle em q = 1e-3): %s" % ("OK" if c1_ok else "FALHA"))
    log_("S2 (confirmados): %d de %d" % (n_s2, total))
    log_("S3 (contraexemplos): %d" % len(s3_lista))
    log_("S4 (inconclusivos): %d" % len(s4_lista))
    log_("Maior largura teto - piso em q = 1e-5 e 1e-4: %s" % mpmath.nstr(pior_largura, 3))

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

    with open(os.path.join(pasta, 'tabela_t6b.csv'), 'w', newline='', encoding='utf-8') as fh:
        wcsv = csv.writer(fh)
        wcsv.writerow(['classe', 'q', 'piso_X', 'teto_X', 'piso_nat', 'teto_nat',
                       'piso_X_menos_teto_nat', 'P_PGM_X', 'ganho_otima_sobre_PGM_X', 'status'])
        wcsv.writerows(linhas_csv)

    log_("")
    log_("Tempo total: %.0f s" % (time.time() - t0))
    if s1_falhas or not c1_ok:
        final = "RESULTADO: TESTE INVALIDO (%s)" % ("violacao de S1" if s1_falhas else "falha no controle C1")
    elif s3_lista:
        final = "RESULTADO: NAO PASSOU (%d contraexemplo(s) S3)" % len(s3_lista)
    elif n_s2 == total:
        final = "RESULTADO: PASSOU nos testes realizados (%d/%d pontos S2 em q = 1e-5 e 1e-4) — nao e prova e nao substitui auditoria" % (n_s2, total)
    else:
        final = "RESULTADO: INCONCLUSIVO (%d/%d confirmados, %d sem separacao, 0 contraexemplos)" % (n_s2, total, len(s4_lista))
    log_(final)

    with open(os.path.join(pasta, 'resumo.txt'), 'w', encoding='utf-8') as fh:
        fh.write("\n".join(linhas) + "\n")
    print("Arquivos em: %s" % pasta)
    return 0


if __name__ == '__main__':
    sys.exit(main())
