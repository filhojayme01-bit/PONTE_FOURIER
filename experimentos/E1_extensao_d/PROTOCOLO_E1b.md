# PROTOCOLO E1b — ponta forte (q → 0) para d = 4 (experimento separado, exploratório)

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direção da pesquisa
**Elaboração:** com Claude (Anthropic), sob direção do autor
**Data do pré-registro:** 10/12/2026

> Registrado no Git **antes** de rodar d = 4. Critérios e grade não mudam depois.

## 0. O que fica preservado

Lema 1, K3 e E1 (commit 95c9d8c) ficam como estão. O E1b só acrescenta. Tudo vale "nos testes
realizados", é exploratório e condicional à auditoria do Lema 1.

## 1. Por que

O E1.2 (d = 4) passou em q ≥ 0,001, mas a classe mais próxima, (0,1,2,3,3,4,2,1), tem g ≈ 10⁻⁴³
em q = 0,001 e cai como q¹⁴. Abaixo de 0,001 não havia nada. O E1b olha de q = 10⁻³ até 10⁻¹² e
mede, para cada classe, a lei g ≈ c·q^k.

## 2. Método

- Mesmo modelo do E1. Grade fixa: q = 10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶, 10⁻⁸, 10⁻¹⁰, 10⁻¹².
- Duas precisões: 250 e 320 dígitos. Ponto confirmado só se |g| > 10·|g₂₅₀ − g₃₂₀|.
- Expoente local entre pontos vizinhos; coeficiente c = g/q^k no menor q.
- Script: `E1b_forte_assintotica.py`.

## 3. Critérios (por classe e global)

Por classe — **ASSINTÓTICA-POSITIVA** se: g > 0 confirmado em todos os pontos usados; ao menos 4
pontos; os 3 últimos expoentes a menos de 10⁻³ do mesmo inteiro k ≥ 1; c > 0 estável (variação
relativa < 10⁻⁶ entre os 2 últimos). **NEGATIVA** se algum g < 0 confirmado. Senão **SEM CONCLUSÃO**.

Global — **PASSA** (todas assintótica-positivas) / **NÃO PASSA** (alguma negativa) / **INCONCLUSIVO**.

## 4. Portão d = 3 (obrigatório)

Reproduzir a tabela 9922e05 e o K3: classe (0,1,2,2,3,1) com k = 7 e c = 2/9; as outras 14 com
k = 1 e c = (2/9)(√R − 4), R ∈ {20, 25, 26, 29, 36}, todos os 5 valores presentes (erro relativo
< 10⁻¹²). Nota do produtor antes do registro: o portão d = 3 foi rodado no ambiente do Claude para
testar o código e **passou**; **d = 4 não foi rodado por ninguém** antes deste registro.

## 5. Riscos e limites

- **Não é prova:** uma lei de potência estável até 10⁻¹² é forte indício, não demonstração para
  todo q > 0. A prova da ponta forte para d = 4 exigiria a conta exata (como 9922e05/783d194),
  que fica para depois da auditoria do Lema 1.
- **Expoentes muito altos:** se alguma classe tiver g abaixo da precisão nos menores q, ela fica
  SEM CONCLUSÃO (e o resultado global INCONCLUSIVO), não "positiva".
- **Tempo:** alta precisão; d = 4 pode levar de 10 a 40 minutos.

## 6. Depois de rodar

Registrar no Git a saída antes de interpretar. Se PASSA: E1 + E1b cobrem d = 4 de q = 10⁻¹² a 0,99
(numérico) e a ponta fraca na 1ª ordem (exato). Se INCONCLUSIVO: E1c só nas classes sem conclusão,
pré-registrado. Se NÃO PASSA: registrar o contraexemplo e conferir em precisão maior.
