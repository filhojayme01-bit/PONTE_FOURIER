# T3_exploratorio - NAO PRE-REGISTRADO

Autor do projeto: Jayme Rodini Filho. Contas feitas pelo Claude (Anthropic)
em 30/11/2026, no ambiente dele, SEM criterio fixado antes. Servem so para
rastrear como a hipotese do T3 surgiu. NAO sao confirmacao.

d = 3 (N = 6), 1 copia, todos os 720 arranjos, PGM:
- O natural maximiza |c(1)| (vizinhos mais parecidos), mas NAO |c(2)|:
  624 de 720 arranjos superam o natural em |c(1)| ou |c(2)| (gaussiana).
- Pesos decrescentes genericos: natural NAO e o pior em 134 de 400 perfis.
- Log-concavos aleatorios: 13-14 de 400 falharam; 8 conferidos com 50 casas,
  diferencas de 5.9e-6 a 4.4e-4 (reais). Padrao: "plato e penhasco",
  ex.: w/w0 = (1, 0.914, 0.794, 0.022).
- Gaussiana periodizada, 30 sigmas em [0.3, 12]: 0 falhas; o unico alarme
  (sigma = 12, double) era arredondamento: com 50 casas o natural continua
  o pior. Familia exp(-alpha n^p), p = 1, 1.5, 2, 3, 25 alphas: 0 falhas.
