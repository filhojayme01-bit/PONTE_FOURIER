# roda_cronometrado.py
# Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
# Projeto PONTE_FOURIER - item 7 do MAPA_DA_PROVA_L1: reproducao do Lema 1 em ambiente limpo.
#
# O que faz:
#   - roda UM script congelado, sem altera-lo (confere o SHA-256 antes e depois);
#   - mede o tempo de relogio;
#   - mostra a saida na tela e guarda tudo num log;
#   - anota as versoes (Python, python-flint, FLINT, mpmath);
#   - confere se os arquivos de resultados/ ficaram iguais aos do commit (git status);
#   - acrescenta uma linha na tabela logs\tabela_repro.csv.
#
# Uso (na raiz da copia limpa, ambiente repro_l1 ativo):
#   python C:\Users\filho\REPRO_L1_ferramentas\roda_cronometrado.py scripts\L1_ponta_forte.py

import sys
import os
import subprocess
import time
import hashlib
import json
import csv
import platform
import datetime
from pathlib import Path

FERRAMENTAS = Path(__file__).resolve().parent
LOGS = FERRAMENTAS / "logs"
TABELA = LOGS / "tabela_repro.csv"


def sha256(caminho):
    h = hashlib.sha256()
    with open(caminho, "rb") as f:
        for bloco in iter(lambda: f.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def git(*args):
    r = subprocess.run(["git", *args], capture_output=True, text=True,
                       encoding="utf-8", errors="replace")
    return r.returncode, r.stdout.strip()


def versoes():
    import flint
    import mpmath
    return {
        "python": sys.version.split()[0],
        "python_flint": flint.__version__,
        "FLINT": getattr(flint, "__FLINT_VERSION__", "nao exposto"),
        "mpmath": mpmath.__version__,
        "sistema": platform.platform(),
    }


def main():
    if len(sys.argv) != 2:
        print("Uso: python roda_cronometrado.py scripts\\NOME.py  (na raiz da copia limpa)")
        sys.exit(2)

    raiz = Path.cwd()
    alvo = Path(sys.argv[1])

    if not (raiz / ".git").exists():
        print("ERRO: rode na raiz da copia limpa (a pasta que tem .git).")
        sys.exit(2)
    if not alvo.exists():
        print(f"ERRO: script nao encontrado: {alvo}")
        sys.exit(2)

    # --- estado antes ---
    _, head = git("rev-parse", "--short", "HEAD")
    _, tag = git("describe", "--tags", "--exact-match", "HEAD")
    _, scripts_sujos = git("status", "--porcelain", "--", "scripts")
    if scripts_sujos:
        print("AVISO: a pasta scripts/ ja tem alteracoes em relacao ao commit:")
        print(scripts_sujos)
    sha_antes = sha256(alvo)
    v = versoes()

    LOGS.mkdir(parents=True, exist_ok=True)
    carimbo = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    log_path = LOGS / f"{alvo.stem}_{carimbo}.log"

    # UTF-8 so na saida (evita erro de acento/simbolo no Windows); nao mexe na conta.
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"

    print(f"== Rodando {alvo} | HEAD {head} | tag {tag or '-'} ==")
    linhas = []
    t0 = time.perf_counter()
    with open(log_path, "w", encoding="utf-8") as log:
        log.write(f"# script: {alvo}\n# HEAD: {head}  tag: {tag or '-'}\n")
        log.write(f"# versoes: {json.dumps(v)}\n# inicio: {carimbo}\n\n")
        proc = subprocess.Popen([sys.executable, "-u", str(alvo)], cwd=raiz, env=env,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, encoding="utf-8", errors="replace")
        for linha in proc.stdout:
            print(linha, end="")
            log.write(linha)
            linhas.append(linha.rstrip("\n"))
        codigo = proc.wait()
    tempo = time.perf_counter() - t0

    # --- estado depois ---
    sha_depois = sha256(alvo)
    script_inalterado = (sha_antes == sha_depois)
    _, st = git("status", "--porcelain", "--untracked-files=all", "--", "resultados")
    diferentes = [l for l in st.splitlines() if l.strip()]

    marcadas = [l.strip() for l in linhas if "RESULTADO" in l.upper()]
    if marcadas:
        resultado = " || ".join(marcadas)
    else:
        nao_vazias = [l.strip() for l in linhas if l.strip()]
        resultado = "(sem linha RESULTADO) ultimas: " + " || ".join(nao_vazias[-3:])

    resumo = {
        "script": str(alvo),
        "sha256_script": sha_antes,
        "script_inalterado": script_inalterado,
        "HEAD": head,
        "tag": tag or "",
        "codigo_saida": codigo,
        "tempo_s": round(tempo, 2),
        "versoes": v,
        "resultados_diferentes_do_commit": diferentes,
        "resultado": resultado,
        "log": str(log_path),
    }
    with open(LOGS / f"{alvo.stem}_{carimbo}_resumo.json", "w", encoding="utf-8") as f:
        json.dump(resumo, f, ensure_ascii=False, indent=2)

    novo = not TABELA.exists()
    with open(TABELA, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";")
        if novo:
            w.writerow(["data", "script", "HEAD", "sha256_script", "codigo_saida", "tempo_s",
                        "python", "python_flint", "FLINT", "mpmath",
                        "n_resultados_diferentes", "resultado"])
        w.writerow([carimbo, str(alvo), head, sha_antes, codigo, f"{tempo:.2f}",
                    v["python"], v["python_flint"], v["FLINT"], v["mpmath"],
                    len(diferentes), resultado])

    print()
    print("---------------------------------------------------------------")
    if diferentes:
        print("Arquivos em resultados/ diferentes do commit:")
        for l in diferentes:
            print("   ", l)
    if not script_inalterado:
        print("ANOMALIA: o script mudou durante a execucao (SHA-256 diferente).")
    if codigo != 0:
        print(f"ANOMALIA: o script terminou com codigo {codigo} (erro).")
    print(f"REPRO: {alvo.name} | codigo={codigo} | tempo={tempo:.1f} s | "
          f"script inalterado={'SIM' if script_inalterado else 'NAO'} | "
          f"resultados iguais ao commit={'SIM' if not diferentes else 'NAO (' + str(len(diferentes)) + ')'} | "
          f"{resultado}")


if __name__ == "__main__":
    main()
