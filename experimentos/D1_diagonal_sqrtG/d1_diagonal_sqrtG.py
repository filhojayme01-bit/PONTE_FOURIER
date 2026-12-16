# d1_diagonal_sqrtG.py
# Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
# Projeto PONTE_FOURIER - experimento D1 (pre-registrado em 333c835:
#   experimentos/D1_diagonal_sqrtG/PROTOCOLO_D1.md, rev. 1)
#
# Pergunta: no arranjo natural, a diagonal de sqrt(G) e' constante?
# (Criterio de Sasaki et al. 1998: para estados puros linearmente independentes e
#  equiprovaveis, a PGM comum e' otima se e somente se diag(sqrt(G)) e' constante.)
#
# NAO faz parte da prova do Lema 1. NAO altera nenhum arquivo congelado.
# Segue o protocolo ao pe' da letra: definicoes (secao 2), grade (secao 4),
# metodo (secao 5), portoes P1-P4 e controle C (secao 6), criterio (secao 7).
#
# Uso (na raiz do repositorio, ambiente repro_l1):
#   python experimentos\D1_diagonal_sqrtG\d1_diagonal_sqrtG.py

import sys
import json
import time
from fractions import Fraction as Fr
from pathlib import Path

try:
    from flint import arb, acb, acb_mat, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint==0.9.0")

RAIZ = Path(__file__).resolve().parents[2]
SAIDA = RAIZ / "resultados" / "D1_diagonal_sqrtG"

PREC_BASE = 256           # protocolo, secao 5.1
PREC_REPETICAO = 1024     # protocolo, secao 7 (so' para pontos INCONCLUSIVOS)
CAUDA_MAX_EXP2 = -300     # protocolo, secao 5.2: cauda < 2^-300

NATURAL = (0, 1, 2, 3, 2, 1)                       # protocolo, secao 2
PESOS_CONTROLE = (Fr(1, 2), Fr(0), Fr(1, 4), Fr(0), Fr(1, 4), Fr(0))  # secao 6

# Grade fixada no protocolo (secao 4): 26 pontos, fracoes exatas.
GRADE = ([Fr(1, 100000), Fr(1, 10000), Fr(1, 1000), Fr(1, 100)]
         + [Fr(k, 20) for k in range(1, 20)]
         + [Fr(97, 100), Fr(98, 100), Fr(99, 100)])
assert len(GRADE) == 26


# ---------------------------------------------------------------- utilidades
def arb_de(fr):
    return arb(fr.numerator) / fr.denominator


def exclui_zero(x):
    """arb: True se a bola esta' inteira de um lado do zero (certificado)."""
    return bool(x > 0) or bool(x < 0)


def contem_zero(x):
    return not exclui_zero(x)


def fmt(x, dig=20):
    """Enclosure rigorosa em texto (a string do Arb contem o valor verdadeiro)."""
    return x.str(dig)


def omega_tabela():
    om = acb(arb(1) / 2, arb(3).sqrt() / 2)       # e^(2 pi i / 6)
    return [om ** j for j in range(6)]


# ---------------------------------------------------------------- theta
def escolhe_K(q):
    """Menor K com 2*q^(K^2)/(1-q^(2K+1)) < 2^-300 (verificado em Arb)."""
    limite = arb(2) ** CAUDA_MAX_EXP2
    K = 1
    while True:
        cauda = 2 * q ** (K * K) / (1 - q ** (2 * K + 1))
        if bool(cauda < limite):
            return K, cauda
        K += 1


def thetas(q):
    """theta_k(q) = sum_m q^((k+6m)^2), k=0..3, com bola de cauda (secao 5.2)."""
    K, cauda = escolhe_K(q)
    raio = cauda.upper()
    th = []
    for k in range(4):
        s = arb(0)
        for n in range(-K + 1, K):
            if n % 6 == k % 6:
                s += q ** (n * n)
        th.append(s + arb(0, raio))
    return th, K


# ---------------------------------------------------------------- G e sqrt(G)
def gram(pesos, OM):
    """G[a][b] = sum_f w_f omega^(f(a-b)), a,b in {0,1,2} (secao 2)."""
    linhas = []
    for a in range(3):
        linha = []
        for b in range(3):
            s = acb(0)
            for f in range(6):
                s += pesos[f] * OM[(f * (a - b)) % 6]
            linha.append(s)
        linhas.append(linha)
    return acb_mat(linhas)


def raiz_psd(G, multiplos=False):
    """Secao 5, passos 4-6. Retorna (S, autovalores, P1_ok, motivo)."""
    try:
        lam = G.eig(multiple=True) if multiplos else G.eig()
    except Exception as e:                      # nao isolou: P1 falha
        return None, None, False, f"eig falhou: {e}"
    if len(lam) != 3:
        return None, lam, False, "eig nao devolveu 3 autovalores"
    if not all(bool(l.real > 0) for l in lam):
        return None, lam, False, "autovalor sem parte real > 0 certificada"
    mu = [l.sqrt() for l in lam]
    e1 = mu[0] + mu[1] + mu[2]
    e2 = mu[0] * mu[1] + mu[0] * mu[2] + mu[1] * mu[2]
    e3 = mu[0] * mu[1] * mu[2]
    I = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    try:
        S = (e1 * G + e3 * I) * (G + e2 * I).inv()
    except Exception as e:
        return None, lam, False, f"inversa falhou: {e}"
    return S, lam, True, ""


def analisa(pesos, multiplos=False):
    """Calcula d_i, Delta e os portoes P1-P4 para uma Gram."""
    OM = omega_tabela()
    G = gram(pesos, OM)
    S, lam, p1, motivo = raiz_psd(G, multiplos=multiplos)
    r = {"P1": p1, "motivo_P1": motivo}
    if not p1:
        r.update(P2=False, P3=False, P4=False)
        return r
    d = [S[i, i] for i in range(3)]
    # P2: d0 - d2 contem 0 (previsao por simetria)
    r["P2"] = contem_zero((d[0] - d[2]).real) and contem_zero((d[0] - d[2]).imag)
    # P3: (sqrt G)^2 contem G, entrada por entrada
    R = S * S - G
    r["P3"] = all(contem_zero(R[i, j].real) and contem_zero(R[i, j].imag)
                  for i in range(3) for j in range(3))
    # P4: parte imaginaria de cada d_i contem 0
    r["P4"] = all(contem_zero(x.imag) for x in d)
    delta = d[0].real - d[1].real
    r.update(d=[x.real for x in d], delta=delta,
             autovalores=[l.real for l in lam],
             delta_exclui_zero=exclui_zero(delta))
    return r


def pesos_natural(q):
    th, K = thetas(q)
    quad = [th[NATURAL[f]] ** 2 for f in range(6)]
    soma = quad[0] + quad[1] + quad[2] + quad[3] + quad[4] + quad[5]
    return [x / soma for x in quad], K


def ponto(qfr, prec):
    ctx.prec = prec
    q = arb_de(qfr)
    pesos, K = pesos_natural(q)
    r = analisa(pesos)
    r["K"] = K
    r["prec"] = prec
    return r


def controle():
    ctx.prec = PREC_BASE
    pesos = [arb_de(w) for w in PESOS_CONTROLE]
    # O controle tem autovalor repetido (circulante com w_2 = w_4), por isso o
    # isolamento de autovalores simples nao se aplica: usa-se a rotina certificada
    # que admite multiplicidade (o protocolo so' exige, no controle, que Delta contenha 0).
    return analisa(pesos, multiplos=True)


# ---------------------------------------------------------------- principal
def main():
    t0 = time.perf_counter()
    SAIDA.mkdir(parents=True, exist_ok=True)
    linhas = []

    def out(s=""):
        print(s)
        linhas.append(s)

    out("D1 - diagonal de sqrt(G) no arranjo natural (pre-registro 333c835, rev. 1)")
    out(f"prec base = {PREC_BASE} bits; repeticao = {PREC_REPETICAO} bits; cauda < 2^{CAUDA_MAX_EXP2}")
    out("")

    # ---- controle C
    rc = controle()
    if rc["P1"]:
        controle_ok = contem_zero(rc["delta"])
        out(f"CONTROLE C: pesos (1/2,0,1/4,0,1/4,0)  Delta = {fmt(rc['delta'])}  "
            f"-> {'OK (contem 0)' if controle_ok else 'FALHOU (exclui 0)'}")
    else:
        controle_ok = False
        out(f"CONTROLE C: FALHOU no calculo ({rc['motivo_P1']})")
    out("")

    # ---- grade
    resultados = []
    invalido = not controle_ok
    out(f"{'q':>12} | {'prec':>4} | P1 P2 P3 P4 | {'Delta = d0 - d1 (bola)':<48} | status")
    for qfr in GRADE:
        r = ponto(qfr, PREC_BASE)
        repetido = False
        portoes = r["P1"] and r["P2"] and r["P3"] and r["P4"]
        if portoes and not r["delta_exclui_zero"]:
            r = ponto(qfr, PREC_REPETICAO)       # unica repeticao permitida (secao 7)
            repetido = True
            portoes = r["P1"] and r["P2"] and r["P3"] and r["P4"]
        if not portoes:
            status = "INVALIDO (portao)"
            invalido = True
        elif r["delta_exclui_zero"]:
            status = "NAO CONSTANTE"
        else:
            status = "INCONCLUSIVO"
        g = lambda k: "ok" if r[k] else "X "
        dtxt = fmt(r["delta"]) if r.get("delta") is not None else "-"
        out(f"{str(qfr):>12} | {r['prec']:>4} | {g('P1')} {g('P2')} {g('P3')} {g('P4')} | {dtxt:<48} | {status}"
            + ("  (repetido a 1024 bits)" if repetido else ""))
        item = {"q": str(qfr), "prec": r["prec"], "K": r.get("K"),
                "P1": r["P1"], "P2": r["P2"], "P3": r["P3"], "P4": r["P4"],
                "motivo_P1": r.get("motivo_P1", ""), "repetido_1024": repetido,
                "status": status}
        if r.get("d") is not None:
            item["d0"] = fmt(r["d"][0], 30)
            item["d1"] = fmt(r["d"][1], 30)
            item["d2"] = fmt(r["d"][2], 30)
            item["delta"] = fmt(r["delta"], 30)
        resultados.append(item)

    n_nc = sum(1 for x in resultados if x["status"] == "NAO CONSTANTE")
    n_in = sum(1 for x in resultados if x["status"] == "INCONCLUSIVO")
    out("")
    out("Detalhe dos pontos (d0, d1, d2 em bolas Arb):")
    for x in resultados:
        if "d0" in x:
            out(f"  q = {x['q']}: d0 = {x['d0']}, d1 = {x['d1']}, d2 = {x['d2']}")
    out("")
    out(f"pontos NAO CONSTANTE: {n_nc}/26   INCONCLUSIVOS: {n_in}   controle: {'OK' if controle_ok else 'FALHOU'}")
    out(f"tempo: {time.perf_counter() - t0:.1f} s")

    if invalido:
        veredito = "INVALIDO"
        frase = ("D1 INVALIDO - controle ou portao falhou; nenhum valor do D1 deve ser usado")
    elif n_nc == 26:
        veredito = "PASSA"
        frase = ("D1 PASSA - diagonal de sqrt(G) do arranjo natural NAO constante (certificado) "
                 "nos 26 pontos; controle OK")
    else:
        veredito = "INCONCLUSIVO"
        frase = (f"D1 INCONCLUSIVO - {n_nc}/26 pontos NAO CONSTANTE certificados, "
                 f"{n_in} inconclusivos mesmo a 1024 bits; controle OK")
    out(f"RESULTADO: {frase}")

    (SAIDA / "relatorio_D1.txt").write_text("\n".join(linhas) + "\n", encoding="utf-8")
    resumo = {"experimento": "D1", "pre_registro": "333c835 (PROTOCOLO_D1.md rev. 1)",
              "autor": "Jayme Rodini Filho (ORCID 0009-0001-6018-1507)",
              "veredito": veredito, "controle_ok": controle_ok,
              "controle_delta": fmt(rc["delta"], 30) if rc.get("delta") is not None else None,
              "pontos": resultados}
    (SAIDA / "resumo_D1.json").write_text(json.dumps(resumo, ensure_ascii=False, indent=2),
                                           encoding="utf-8")


if __name__ == "__main__":
    main()
