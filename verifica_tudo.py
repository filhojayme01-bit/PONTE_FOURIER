# verifica_tudo.py
# Author: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
# PONTE_FOURIER - Lemma 1 (d = 3 states on N = 6 frequencies)
#
# FOR REFEREES. One command that:
#   1. checks that the 7 proof scripts (and the supplementary D1 script) are
#      byte-identical to the archived versions (Git blob ids, see HISTORICO.md;
#      the check is independent of line endings and does not need git);
#   2. runs the 7 proof scripts one after another, in the order of their
#      original commits, and compares each final "RESULTADO:" line with the
#      archived one;
#   3. runs the supplementary experiment D1 (not part of the proof).
#
# The scripts write their outputs into resultados/ and overwrite the archived
# files there. Run it on a fresh copy of the repository.
#
# Usage (repository root; Python 3.14, python-flint 0.9.0, mpmath 1.3.0, sympy 1.14.0):
#   python verifica_tudo.py                    (integrity + all runs, about 6 minutes)
#   python verifica_tudo.py --integrity-only   (only step 1, a few seconds)
#
# The author's own workflow runs the scripts one at a time; this file only
# chains them for convenience. It does not modify any script.

import sys
import os
import hashlib
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# (script, original commit, Git blob id, expected final line)
PROOF = [
    ("scripts/L1_ponta_forte.py", "b6f7a82",
     "8e0a9dae0b59fa290eaca539abfd043462a827ae",
     "RESULTADO: EXPANSAO EXATA VALIDADA (Lema 1 NAO concluido: faltam resto e positividade)"),
    ("scripts/L1_cauda_certificada.py", "783d194",
     "8bfb4522a13c5c3eca442d38e0f96ef5eb1d5af8",
     "RESULTADO: L1 ponta forte FECHADO - g(q) > 0 em (0, 1/4] (C1..C7 passaram)"),
    ("scripts/L1_fraca_tabela_p2.py", "e1ab2db",
     "a6769f7687dd9b012d980356b7a2f008f3bdf689",
     "RESULTADO: tabela p^2 OK - os 15 concorrentes tem coef p^2 > 0 (min 7/54); "
     "nenhuma classe empatada; ponta fraca AINDA NAO certificada"),
    ("scripts/L1_forte_tabela.py", "9922e05",
     "14485dd721a3b98f8fcf5f52aca8402d1b189133",
     "RESULTADO: tabela assintotica ponta forte OK - 15 concorrentes com 1o termo > 0 "
     "(14 em q^1, 1 em q^7); NAO e' certificacao da ponta"),
    ("scripts/L1_fraca_certificada.py", "899c022",
     "8f33142002a86a90cb00e4553af2cf1e492b180f",
     "RESULTADO: ponta fraca FECHADA - g_X > 0 para as 15 classes em p em (0, 1/8], "
     "isto e' q em [0.876480, 1)"),
    ("scripts/L1_forte14_certificada.py", "67f354f",
     "bb239505b70846388d0aae136b11010fa00cd5dc",
     "RESULTADO: ponta forte FECHADA para as 14 classes - g_X > 0 em (0, q0_X], "
     "menor q0_X = 0.200000"),
    ("scripts/L1_meio_certificado.py", "00de3f2",
     "cbfd4ea5d8158795fafdde535babffa70344875e",
     "RESULTADO: trecho do meio FECHADO - g_X > 0 para as 15 classes em [1/5, 0.8765]; "
     "com as pontas: LEMA 1 COMPLETO (d=3, gaussiana, 1 copia)"),
]

SUPPLEMENTARY = [
    ("experimentos/D1_diagonal_sqrtG/d1_diagonal_sqrtG.py", "b173d8a",
     "af4fe48a1b4afe9cf406de1bdd1fba6aa5734e52",
     "RESULTADO: D1 PASSA - diagonal de sqrt(G) do arranjo natural NAO constante "
     "(certificado) nos 26 pontos; controle OK"),
]


def git_blob_id(path):
    """Git blob id of the file with line endings normalized to LF (same as git)."""
    data = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha1(b"blob %d\x00" % len(data) + data).hexdigest()


def check_integrity(entries):
    ok = True
    for rel, commit, blob, _ in entries:
        p = ROOT / rel
        if not p.exists():
            print(f"  MISSING   {rel}")
            ok = False
            continue
        got = git_blob_id(p)
        same = (got == blob)
        ok &= same
        print(f"  {'OK      ' if same else 'MODIFIED'}  {rel}  (commit {commit}, blob {got[:12]})")
    return ok


def run(entries, label):
    ok = True
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    for i, (rel, commit, _, expected) in enumerate(entries, 1):
        t0 = time.perf_counter()
        proc = subprocess.run([sys.executable, str(ROOT / rel)], cwd=ROOT, env=env,
                              capture_output=True, text=True,
                              encoding="utf-8", errors="replace")
        dt = time.perf_counter() - t0
        lines = [l.strip() for l in proc.stdout.splitlines() if l.strip().startswith("RESULTADO:")]
        last = lines[-1] if lines else "(no RESULTADO line)"
        same = (proc.returncode == 0 and last == expected)
        ok &= same
        print(f"  [{label} {i}/{len(entries)}] {'OK  ' if same else 'FAIL'}  {rel}  "
              f"(exit {proc.returncode}, {dt:.1f} s)")
        if not same:
            print(f"      expected: {expected}")
            print(f"      got:      {last}")
            if proc.returncode != 0:
                print("      stderr (last lines):")
                for l in proc.stderr.strip().splitlines()[-5:]:
                    print("        " + l)
    return ok


def main():
    integrity_only = "--integrity-only" in sys.argv
    t0 = time.perf_counter()
    print("PONTE_FOURIER - Lemma 1: verifica_tudo")
    print(f"Python {sys.version.split()[0]}")
    try:
        import flint
        import mpmath
        print(f"python-flint {flint.__version__}  FLINT {getattr(flint, '__FLINT_VERSION__', '?')}"
              f"  mpmath {mpmath.__version__}")
    except ImportError as e:
        print(f"missing package: {e}")
    print()

    print("1. Integrity (Git blob ids, see HISTORICO.md):")
    integ = check_integrity(PROOF + SUPPLEMENTARY)
    print()
    if integrity_only:
        print(f"VERIFICA_TUDO: integrity {'OK' if integ else 'FAILED'} (runs skipped)")
        return

    print("2. Proof scripts (in the order of their original commits):")
    proof_ok = run(PROOF, "proof")
    print()
    print("3. Supplementary experiment D1 (not part of the proof):")
    supp_ok = run(SUPPLEMENTARY, "D1")
    print()
    print(f"total time: {time.perf_counter() - t0:.1f} s")
    verdict = "OK" if (integ and proof_ok and supp_ok) else "FAILED"
    print(f"VERIFICA_TUDO: {verdict} - integrity {'OK' if integ else 'FAILED'}, "
          f"proof {'7/7 OK' if proof_ok else 'FAILED'}, D1 {'OK' if supp_ok else 'FAILED'}")


if __name__ == "__main__":
    main()
