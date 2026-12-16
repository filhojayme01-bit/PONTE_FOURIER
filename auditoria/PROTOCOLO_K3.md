# PROTOCOLO K3 — conferência cega e exata dos coeficientes q⁷–q¹¹ (Lema 1, PONTE_FOURIER)

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direção da pesquisa
**Elaboração:** com Claude (Anthropic), sob direção do autor
**Data do pré-registro:** 04/12/2026
**Relação:** item 3 do roteiro de auditoria (MAPA_DA_PROVA_L1.md, seções 10–11); K3 ficou
**aberto** no C1b (`auditoria/COMPARACAO_C1b.md`), com só concordância numérica.

> Este protocolo é registrado no Git **antes** de qualquer cálculo. Depois do registro ele não
> muda em função de resultados. Se for preciso mudar algo **antes** de rodar a rota B, cria-se
> `PROTOCOLO_K3_v2.md` com o motivo; o v1 fica como está.
> Scripts e resultados da prova continuam congelados (tag `congela-L1-T6`). Nada aqui os altera.

---

## 1. Objeto

- Classe X = (0,1,2,2,3,1) (classe dominante da ponta forte) e arranjo natural N = (0,1,2,3,2,1).
- g(q) = P_X(q) − P_N(q), expandida em torno de q = 0 (q > 0).
- **K3:** os coeficientes exatos de q⁷, q⁸, q⁹, q¹⁰, q¹¹ de g.
- **K3.0 (complementar):** os coeficientes de q⁰ a q⁶ (o resultado original diz que são todos 0).
- Valores originais: `resultados/L1_ponta_forte/coeficientes_exatos.txt` (commit b6f7a82).
  **Não são abertos** antes do registro da saída da rota B (seção 4).

## 2. Ordem das rotas

1. **Rota B (cega, externa)** — primeiro. Uma ou duas sessões novas de IA (B1, B2).
2. Comparação B × original (seção 4), registrada no Git.
3. **Rota A (produtor, rota alternativa)** — só depois do passo 2. Classificada como
   reprodução interna; **não** muda a classificação da rota B.

Lean fica fora desta etapa.

## 3. Rota B — regras

### 3.1 Quem pode ser a sessão B
- Sessão **nova**, sem memória ou histórico ligado, sem acesso a esta conversa, ao MAPA, ao
  STATUS, aos scripts ou aos resultados.
- **Não** pode ser a sessão de IA que participou das revisões do MAPA nem esta sessão do Claude
  (as duas já viram material da prova).
- Precisa executar código (Python com SymPy ou equivalente), porque a conta é longa.

### 3.2 O que a sessão B recebe
- **Somente** o texto de `auditoria/K3_PEDIDO_CEGO.md`, colado sem acréscimos.
- Nenhuma narrativa ("pior caso", "Lema 1", criptografia), nenhum coeficiente, nenhuma dica de
  qual coeficiente é o primeiro não nulo, nenhum resultado esperado.
- Se a sessão pedir valores esperados: responder "não posso informar".
- Perguntas sobre as **definições**: responder só com o texto do próprio pedido.

### 3.3 Método exigido (rota espectral — diferente da rota original por e₁, e₂, e₃)
Fixado no pedido cego:
1. Trabalhar com x = q². Conferir que w_f e G dependem só de x.
2. Autovalor grande λ₁(x): série exata em x; conferir que ele é simples em x = 0.
3. Subespaço dos dois autovalores pequenos: **redução efetiva** (por exemplo, matriz efetiva
   2×2 no complemento do autovetor grande, dividida por x) **antes** de calcular projetores.
   Proibido dividir direto por diferenças de autovalores que se anulam em x = 0.
4. Conferir **explicitamente** que os dois autovalores da matriz efetiva em x = 0 são
   distintos. Se não forem: parar e declarar INCONCLUSIVO (não forçar a separação).
5. Ramos positivos explícitos: √λ₁ = raiz positiva; √λ_j = q·√(λ_j/x), com a raiz positiva
   de λ_j(x)/x na origem (q > 0).
6. Projetores Π_k em série exata; P = (1/3) Σ_i (Σ_k √λ_k·(Π_k)_ii)².
7. **Ordem de truncamento justificada:** dizer até que potência de x cada objeto foi calculado
   e por que isso basta para q¹¹; **repetir com uma ordem a mais** e mostrar que c₀…c₁₁ não mudam.
8. **Autoverificação numérica:** em q = 0,05 e q = 0,1, comparar a soma c₀ + … + c₁₁q¹¹ com g
   calculado direto (autovalores/autovetores numéricos, ≥ 50 dígitos). Informar a diferença.
9. **Atalhos:** toda simplificação (simetria, estrutura da matriz) é conferida numericamente
   contra a definição antes de ser usada. (No C1, duas sessões trocaram G por uma fórmula
   "circulante" falsa; ver `auditoria/COMPARACAO_C1b.md`.)

### 3.4 O que se registra
- Saída **inteira** de cada sessão, inclusive erros, tentativas abandonadas e código:
  `auditoria/K3_B1_saida.md` (e `K3_B2_saida.md`, se houver).
- Commit da saída **antes** de abrir `coeficientes_exatos.txt`.
- Proibido completar uma derivação de B depois com material da rota A ou do original.

## 4. Comparação e classificação

Feita pelo autor, depois do commit da saída B:
1. Abrir `resultados/L1_ponta_forte/coeficientes_exatos.txt`.
2. Comparar c₇…c₁₁ (K3) e c₀…c₆ (K3.0) por **igualdade exata** (frações; ou forma a + b√3 com
   a, b frações). Concordância decimal **não** conta.
3. Registrar em `auditoria/COMPARACAO_K3.md`.

Classificação de cada sessão:
- **CONFIRMADO:** os cinco coeficientes exatos são iguais aos originais (e K3.0 bate) e a
  autoverificação numérica da sessão passou.
- **DIVERGENTE:** a sessão entregou valores exatos diferentes **e** a autoverificação dela passou.
- **INCONCLUSIVO:** a sessão não fechou, entregou só decimais, falhou na própria
  autoverificação ou parou no item 3.3.4.

Classificação final do K3:
- Se alguma sessão for DIVERGENTE: **K3 DIVERGENTE** (tem prioridade). Ver seção 6.
- Senão, se alguma for CONFIRMADO: **"K3 confirmado por rota computacional independente e
  cega com IA — não é auditoria humana."**
- Senão: **"K3 inconclusivo pela rota independente; não há divergência demonstrada."**

Se depois a rota A também concordar: acrescenta-se "reprodução interna por rota alternativa do
produtor", sem mudar a classificação acima.

## 5. Alarme estrutural (não é critério de aprovação)

Argumento do produtor, **não verificado** (não entra no pedido cego): as entradas de G estão em
Q(√−3)[[x]] e o polinômio característico tem coeficientes racionais; os dois autovalores
pequenos, depois de divididos por x, devem começar em valores distintos com discriminante
quadrado perfeito, o que faz λ₁, λ₂, λ₃ serem séries racionais em x; daí
Σ_k √λ_k·(Π_k)_ii = √3·(série racional em q) e P teria **coeficientes racionais**.
Se a saída B ou o arquivo original tiver parte irracional (b ≠ 0), isso é registrado como
**alarme** em `COMPARACAO_K3.md` e investigado antes de qualquer conclusão.

## 6. Se der DIVERGENTE

- Nada é alterado nos scripts nem nos resultados congelados.
- O STATUS passa a dizer: "Lema 1: coeficiente(s) da classe dominante em verificação (K3
  divergente)".
- Passos seguintes, nesta ordem: rota A; comparação com os coeficientes de Taylor por integral
  de Cauchy já registrados (conferência numérica, MAPA seção 7); decisão do autor por escrito.
- O certificado `783d194` usa esses coeficientes: se o erro for do original, o certificado da
  ponta forte da classe dominante deixa de valer até ser refeito.

## 7. Rota A (depois da comparação B)

- Script novo pelo produtor (Claude), rota espectral exata, sem ler `coeficientes_exatos.txt`
  durante a escrita.
- Classificação fixa: "rota alternativa pelo produtor — não é independente".
- Mesmo critério de igualdade exata da seção 4.
