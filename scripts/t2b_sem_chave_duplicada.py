# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T2b (varias copias, arranjos SEM chave duplicada)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

MUDANCA DE PERGUNTA (declarada explicitamente, ANTES de rodar)
  O T2 deu NAO PASSOU: com k >= 4 copias, um arranjo com pesos num
  "sub-relogio" de frequencias deixou dois segredos quase identicos
  (chave duplicada) e venceu o arranjo natural. A conjectura original
  ("o natural e o pior entre TODOS os arranjos") esta REFUTADA.
  Este teste NAO a recupera. Ele investiga uma conjectura NOVA e mais
  estreita:
    "Entre os arranjos sem chave duplicada, o arranjo natural continua
     sendo o pior caso para o atacante?"

DEFINICAO DE ADMISSIVEL (aprovada pelo autor antes de rodar)
  Semelhanca entre os segredos s e s+j: |c(j)|, com c = Fourier dos pesos.
  Pior par de um arranjo: m(arranjo) = max |c(j)|, j = 1..d-1.
  Um arranjo e ADMISSIVEL se m(arranjo) <= m(natural) + 1e-12,
  ou seja: nenhum par de segredos fica mais parecido do que o par mais
  parecido do arranjo natural.
  - Nao depende de k (|c|^k cresce com |c|).
  - "Exatamente igual" nao serve como definicao: com pesos todos
    positivos nunca ha igualdade exata, e nada seria excluido.
  - PONTO FRACO DECLARADO: o natural e admissivel POR CONSTRUCAO.
    O item 2 abaixo sempre deve dar "sim"; nao e descoberta.
  - Casos na fronteira (a menos de 1e-10 do limite) tem a
    admissibilidade reconferida com 60 casas.

ARRANJOS EQUIVALENTES AO NATURAL
  Girar o relogio de frequencias ou espelha-lo nao muda nada (mesmo
  P_acerto). Esses 2N arranjos nao contam como "outro" arranjo.

ITENS INFORMADOS para cada d, sigma, k
  1. quantos arranjos foram excluidos por chave duplicada
  2. se o natural e admissivel (deve ser sim, por construcao)
  3. o pior arranjo admissivel (nao equivalente ao natural)
  4. a folga: P_acerto(pior admissivel) - P_acerto(natural)
  5. quantos contraexemplos SEM duplicacao existem
     (admissivel, nao equivalente, P_acerto < natural em 60 casas)

METODO (igual ao T1b/T2)
  double faz a triagem; candidatos a menos de 1e-6 do natural sao
  recalculados com 60 casas; o veredito usa SO as 60 casas (tol 1e-40).
  d = 3, 4: exaustivo (verificacao completa).
  d = 5..8: 3000 aleatorios + 6 descidas por trocas para cada k,
  andando SO dentro dos admissiveis (evidencia, NAO prova).

CRITERIOS (definidos ANTES de rodar). PASSA so se todos derem OK.
  C1: zero contraexemplos sem duplicacao (item 5) em todos os casos
      d em 3..8, k em {1, 2, 4, 8}, sigma em {N/4, N/2, N}.
  C2: nenhuma anomalia numerica.

LINGUAGEM: mesmo que passe, a conclusao vale so para a familia de
ruido, parametros e arranjos testados.
"""

import itertools
import sys
import time
from pathlib import Path

import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 60

RAIZ = Path(__file__).resolve().parent.parent
SAIDA = RAIZ / "resultados" / "T2b_sem_chave_duplicada"
SAIDA.mkdir(parents=True, exist_ok=True)

D_LISTA = list(range(3, 9))
K_LISTA = [1, 2, 4, 8]
TOL_ADM = 1e-12
FRONTEIRA = 1e-10
TOL_MP = mp.mpf("1e-40")
MARGEM = 1e-6
N_ALEAT = 3000
N_DESCIDAS = 6
MAX_TENT_INICIO = 5000
SEMENTE = 20261130

anomalias = []
rng = np.random.default_rng(SEMENTE)


def avisa(msg):
    anomalias.append(msg)
    print("  [ANOMALIA] " + msg)


# ======================= double =======================
def espectro_f(N, sigma):
    x = np.arange(N)
    psi = np.zeros(N)
    for k in range(-40, 41):
        psi += np.exp(-np.pi * (x - k * N) ** 2 / sigma ** 2)
    psi /= np.linalg.norm(psi)
    P = np.abs(np.fft.fft(psi)) ** 2
    return P / P.sum()


def pgm_f(G):
    G = (G + G.conj().T) / 2
    w, V = np.linalg.eigh(G)
    w = np.clip(w, 0, None)
    raiz = (V * np.sqrt(w)) @ V.conj().T
    return float(np.sum(np.abs(np.diag(raiz)) ** 2) / G.shape[0])


class Caso:
    def __init__(self, d, sigma):
        self.d, self.N, self.sigma = d, 2 * d, sigma
        self.P = espectro_f(self.N, sigma)
        self.idx = (np.arange(d)[None, :] - np.arange(d)[:, None]) % self.N
        c = np.fft.fft(self.P)
        self.m_nat = float(np.max(np.abs(c[1:d])))
        self.p_nat = [pgm_f(c[self.idx] ** k) for k in K_LISTA]
        # 2N arranjos equivalentes (giro e espelho), como vetor de pesos
        self.equiv = set()
        N = self.N
        for r in range(N):
            for sgn in (1, -1):
                v = self.P[[(sgn * f + r) % N for f in range(N)]]
                self.equiv.add(self.chave(v))

    @staticmethod
    def chave(v):
        return tuple(float(f"{x:.12g}") for x in v)

    def avalia(self, perm, ks=K_LISTA):
        c = np.fft.fft(self.P[perm])
        m = float(np.max(np.abs(c[1:self.d])))
        G1 = c[self.idx]
        return m, [pgm_f(G1 ** k) for k in ks]

    def admissivel(self, m):
        return m <= self.m_nat + TOL_ADM

    def equivalente(self, perm):
        return self.chave(self.P[perm]) in self.equiv


def descida_adm(caso, k, perm):
    N = caso.N
    m, (atual,) = caso.avalia(perm, [k])
    melhorou = True
    while melhorou:
        melhorou = False
        for i in range(N):
            for j in range(i + 1, N):
                q = perm.copy()
                q[i], q[j] = q[j], q[i]
                mq, (v,) = caso.avalia(q, [k])
                if caso.admissivel(mq) and v < atual - 1e-13:
                    perm, atual, melhorou = q, v, True
    return perm


def inicio_admissivel(caso):
    for _ in range(MAX_TENT_INICIO):
        q = rng.permutation(caso.N)
        if caso.admissivel(caso.avalia(q, [1])[0]):
            return q, True
    return np.arange(caso.N), False


# ======================= 60 casas =======================
def espectro_mp(N, sigma):
    s2 = mp.mpf(sigma) ** 2
    psi = []
    for x in range(N):
        v = mp.mpf(0)
        for k in range(-40, 41):
            v += mp.exp(-mp.pi * (x - k * N) ** 2 / s2)
        psi.append(v)
    nr = mp.sqrt(mp.fsum(p * p for p in psi))
    psi = [p / nr for p in psi]
    P = []
    for f in range(N):
        a = mp.fsum(psi[x] * mp.expjpi(-2 * mp.mpf(f * x) / N) for x in range(N))
        P.append(abs(a) ** 2)
    s = mp.fsum(P)
    return [p / s for p in P]


def c_mp(P):
    N = len(P)
    return [mp.fsum(P[f] * mp.expjpi(-2 * mp.mpf(f * j) / N) for f in range(N))
            for j in range(N)]


def pgm_mp(c, d, k):
    N = len(c)
    G = mp.matrix(d, d)
    for a in range(d):
        for b in range(d):
            G[a, b] = c[(b - a) % N] ** k
    E, Q = mp.eighe(G)
    E = [mp.re(e) for e in E]
    if min(E) < -mp.mpf("1e-50"):
        avisa(f"Gram (60 casas) com autovalor negativo {mp.nstr(min(E), 5)}")
    R = Q * mp.diag([mp.sqrt(max(e, 0)) for e in E]) * Q.transpose_conj()
    p = mp.fsum(abs(R[i, i]) ** 2 for i in range(d)) / d
    if not (mp.mpf(1) / d - mp.mpf("1e-30") <= p <= 1 + mp.mpf("1e-30")):
        avisa(f"P_acerto (60 casas) fora de [1/d,1]: {mp.nstr(p, 10)}")
    return p


def m_mp(c, d):
    return max(abs(c[j]) for j in range(1, d))


def vantagem(p, d):
    return (p - 1.0 / d) / (1 - 1.0 / d)


# ======================= execucao =======================
t_ini = time.time()
print("=" * 78)
print("PONTE_FOURIER  T2b (sem chave duplicada, 60 casas)  -  Autor: Jayme Rodini Filho")
print("=" * 78)

lin = ["d,N,sigma,k,modo,triados,excluidos_dup,frac_excluida,natural_admissivel,"
       "P_nat_mp,P_pior_adm,precisao_pior,folga,contraexemplos_sem_dup,pior_perm"]
total_contra = 0
fig_dados = None
inicio_falhou = 0

for d in D_LISTA:
    for frac in (0.25, 0.5, 1.0):
        caso = Caso(d, frac * 2 * d)
        N, sg = caso.N, caso.sigma
        Pm = espectro_mp(N, sg)
        c_nat_mp = c_mp(Pm)
        m_nat_mp = m_mp(c_nat_mp, d)
        p_nat_mp = [pgm_mp(c_nat_mp, d, k) for k in K_LISTA]
        for i, k in enumerate(K_LISTA):
            if abs(float(p_nat_mp[i]) - caso.p_nat[i]) > 1e-6:
                avisa(f"double e 60 casas discordam no natural (d={d}, sigma={sg}, k={k})")
        nat_adm = caso.admissivel(caso.m_nat)

        # registros por k
        n_tri = {k: 0 for k in K_LISTA}
        n_exc = {k: 0 for k in K_LISTA}
        pior_f = {k: (np.inf, None) for k in K_LISTA}   # admissivel, nao equivalente
        cand = {k: {} for k in K_LISTA}                 # para 60 casas
        hist = {"adm": [], "exc": []}

        def registra(perm, m, vals, ks):
            perm_t = tuple(int(t) for t in perm)
            eq = caso.equivalente(perm)
            perto = abs(m - caso.m_nat) < FRONTEIRA
            adm = caso.admissivel(m)
            for v, k in zip(vals, ks):
                i = K_LISTA.index(k)
                n_tri[k] += 1
                if not adm:
                    n_exc[k] += 1
                if eq:
                    continue
                if adm and v < pior_f[k][0]:
                    pior_f[k] = (v, perm_t)
                if v < caso.p_nat[i] + MARGEM and (adm or perto):
                    cand[k][perm_t] = v
            return adm

        if d <= 4:
            modo = "exaustivo"
            for perm in itertools.permutations(range(N)):
                perm = np.array(perm)
                m, vals = caso.avalia(perm)
                adm = registra(perm, m, vals, K_LISTA)
                if d == 4 and frac == 0.5:
                    hist["adm" if adm else "exc"].append(vals[-1])
        else:
            modo = "busca"
            for _ in range(N_ALEAT):
                perm = rng.permutation(N)
                m, vals = caso.avalia(perm)
                adm = registra(perm, m, vals, K_LISTA)
                if d == 6 and frac == 0.5:
                    hist["adm" if adm else "exc"].append(vals[-1])
            for k in K_LISTA:
                for _ in range(N_DESCIDAS):
                    q0, achou = inicio_admissivel(caso)
                    if not achou:
                        inicio_falhou += 1
                    q = descida_adm(caso, k, q0)
                    m, (v,) = caso.avalia(q, [k])
                    registra(q, m, [v], [k])

        # ------- veredito em 60 casas -------
        cache = {}
        for i, k in enumerate(K_LISTA):
            contra = 0
            pior_mp = None
            pior_perm_mp = None
            for perm_t in cand[k]:
                if perm_t not in cache:
                    cache[perm_t] = c_mp([Pm[t] for t in perm_t])
                cm = cache[perm_t]
                if m_mp(cm, d) > m_nat_mp + mp.mpf("1e-40"):
                    continue          # na fronteira e, em 60 casas, inadmissivel
                p = pgm_mp(cm, d, k)
                if pior_mp is None or p < pior_mp:
                    pior_mp, pior_perm_mp = p, perm_t
                if p < p_nat_mp[i] - TOL_MP:
                    contra += 1
            total_contra += contra
            if pior_mp is not None:
                p_pior_txt, prec = mp.nstr(pior_mp, 25), "60_casas"
                folga = mp.nstr(pior_mp - p_nat_mp[i], 6)
                perm_txt = " ".join(map(str, pior_perm_mp))
            elif pior_f[k][1] is not None:
                p_pior_txt, prec = f"{pior_f[k][0]:.12f}", "double(>1e-6)"
                folga = f"{pior_f[k][0] - float(p_nat_mp[i]):.6e}"
                perm_txt = " ".join(map(str, pior_f[k][1]))
            else:
                p_pior_txt, prec, folga, perm_txt = "-", "-", "nenhum_admissivel", "-"
            frac_exc = n_exc[k] / max(n_tri[k], 1)
            print(f"d={d} sig={sg:5.2f} k={k}  triados={n_tri[k]:5d}  excl.dup={n_exc[k]:5d}"
                  f" ({100 * frac_exc:5.1f}%)  nat.adm={'sim' if nat_adm else 'NAO'}"
                  f"  folga={folga}  contraex={contra}  {'OK' if contra == 0 else 'FALHA'}")
            lin.append(f"{d},{N},{sg:.4f},{k},{modo},{n_tri[k]},{n_exc[k]},{frac_exc:.6f},"
                       f"{int(nat_adm)},{mp.nstr(p_nat_mp[i], 25)},{p_pior_txt},{prec},"
                       f"{folga},{contra},{perm_txt}")
            if not nat_adm:
                avisa(f"natural nao admissivel (d={d}, sigma={sg}) - impossivel por construcao")
        if (d == 4 and frac == 0.5):
            fig_dados = (hist, float(p_nat_mp[-1]), d, sg)

(SAIDA / "t2b_itens.csv").write_text("\n".join(lin), encoding="utf-8")

# ---------------- Figura ----------------
hist, p_nat8, d_f, sg_f = fig_dados
fig, ax = plt.subplots(figsize=(8, 4.6))
ax.hist(hist["exc"], bins=80, color="0.75", label="excluidos (chave duplicada)")
ax.hist(hist["adm"], bins=80, color="C0", alpha=0.8, label="admissiveis")
ax.axvline(p_nat8, color="red", lw=2, label="arranjo natural")
ax.set_xlabel("P_acerto da PGM com k = 8 copias")
ax.set_ylabel("quantidade de arranjos")
ax.set_title(f"T2b: todos os arranjos, d={d_f}, sigma={sg_f:g}, k=8")
ax.legend()
fig.suptitle("PONTE_FOURIER T2b - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t2b_sem_chave_duplicada.png", dpi=150)

# ---------------- Veredito ----------------
print("-" * 78)
if inicio_falhou:
    print(f"Aviso: {inicio_falhou} descidas comecaram do natural (nenhum inicio admissivel aleatorio)")
print(f"C1 contraexemplos sem duplicacao (total) : {total_contra}  -> {'OK' if total_contra == 0 else 'FALHA'}")
print(f"C2 anomalias numericas                   : {len(anomalias)}  -> {'OK' if not anomalias else 'FALHA'}")
print(f"Tempo: {time.time() - t_ini:.1f} s")
print(f"Arquivos em: {SAIDA}")
passou = total_contra == 0 and not anomalias
print("RESULTADO: " + ("PASSOU" if passou else "NAO PASSOU"))
sys.exit(0 if passou else 1)
