# A Termodinâmica do Day Trading e Dinâmica de Sistemas Estocásticos: Da Difusão Anómala à Microestrutura de Mercado

## 1. Introdução e Objetivos

Este projeto investiga a aplicação dos princípios da **Mecânica Estatística**, da **Teoria da Informação** e da **Termodinâmica de Não-Equilíbrio** à modelação de mercados financeiros como sistemas estocásticos complexos.

A investigação desdobra-se em duas escalas fundamentais:
1. **Macroestrutura e Difusão Anómala (Fase 1):** Modelação da quebra da hipótese de Markov através do Movimento Browniano Fracionário (fBM), analisando o impacto do atrito viscoso (subdifusão) e da inércia (superdifusão) na geometria do espaço, no Problema de Fuga de Kramers e na Seta do Tempo (Entropia de Shannon).
2. **Microestrutura e Alta Frequência (Fase 2):** Demonstração da inviabilidade termodinâmica da extração de lucro em *day trading*. Analisa-se o colapso microscópico da razão sinal-ruído ($\Delta t \to 0$), a atuação do investidor como um Demónio de Maxwell sujeito ao **Princípio de Landauer** (dissipação por fricção de *spreads* e comissões), a convergência do capital para a **Distribuição de Boltzmann-Gibbs**, a emergência de bolhas via **Modelo de Ising** (Bornholdt, 2001) e a validação empírica com dados reais do S&P 500.

---

## 2. Macroestrutura: Difusão Anómala e Memória Espacial

### 2.1. Equação de Langevin Generalizada
A evolução da variável de estado do preço $S_t$ é governada por uma Equação Diferencial Estocástica (SDE) fracionária:

$$
dS_t = \mu S_t dt + \sigma S_t dW_t^H
$$

onde $\mu$ representa o Coeficiente de Advecção (força determinística), $\sigma$ dita o Coeficiente de Difusão (temperatura do banho térmico) e $dW_t^H$ é o incremento de Wiener fracionário governado pelo Expoente de Hurst ($H \in ]0,1[$). A solução analítica martingala do sistema é dada por:

$$
S_t = S_0 \exp \left( \mu t - \frac{1}{2}\sigma^2 t^{2H} + \sigma W_t^H \right)
$$

### 2.2. Regimes Termodinâmicos e Geometria do Espaço
O parâmetro de Hurst deforma a métrica espacial e define a autocorrelação microscópica dos incrementos:
* **Subdifusão ($H = 0.25$):** Autocorrelação negativa ($\approx -0.29$). O espaço exerce uma força elástica de restauro (viscosidade), gerando flutuações de alta frequência.
* **Difusão Normal ($H = 0.50$):** Passeio aleatório de Markov sem memória (ortogonalidade estocástica), onde a variância escala linearmente com o tempo.
* **Superdifusão ($H = 0.75$):** Autocorrelação positiva ($\approx +0.37$). Domínio da inércia cinética e do efeito de manada, gerando trajetórias balísticas.

### 2.3. Tempo Crítico de Transição ($t^*$)
A transição entre o domínio estocástico (ruído) e o domínio determinístico (sinal advectivo $\mu_{\text{efetivo}} = |\mu - 0.5\sigma^2|$) dita o Tempo Crítico:

$$
\mu_{\text{efetivo}} \cdot t^{*} = \sigma (t^{*})^{H} \implies t^{*} = \left( \frac{\sigma}{\mu_{\text{efetivo}}} \right)^{\frac{1}{1-H}}
$$

### 2.4. Deslocamento Quadrático Médio (MSD), Kramers e Entropia
* **MSD:** A variância estocástica obedece à lei de potência $\langle x^2(t) \rangle \propto t^{2H}$.
* **Fuga de Kramers:** Análise dos Tempos de Primeira Passagem perante barreiras de potencial assimétricas (+30% lucro / -20% perda). O atrito subdifusivo gera o *Paradoxo do Atrito*, provocando colisões prematuras e minimizando a taxa de sobrevivência do ensamble.
* **Seta do Tempo:** A desordem do sistema é quantificada pela Entropia de Shannon $H(X) = -\sum P(x_i) \log_2 P(x_i)$, demonstrando o aumento monotónico da incerteza espacial.

---

## 3. Microestrutura: Termodinâmica de Alta Frequência e Day Trading

### 3.1. O Colapso Sinal-Ruído ($\Delta t \to 0$)
Na resolução microscópica (escala ao minuto, $\Delta t \approx 2.4 \times 10^{-6}$ anos), a magnitude do sinal advectivo d($\mu \Delta t$) colapsa perante a escala da perturbação térmica ($\sigma \sqrt{\Delta t}$):

$$
\lim_{\Delta t \to 0} \frac{\text{Sinal}}{\text{Ruído}} = \lim_{\Delta t \to 0} \frac{\mu \Delta t}{\sigma \sqrt{\Delta t}} = 0
$$

O mercado converge localmente para ruído estocástico puro, anulando qualquer capacidade de extração determinística de informação.

### 3.2. O Demónio de Maxwell e o Princípio de Landauer
O *day trader* atua analogamente ao Demónio de Maxwell, tentando selecionar microestados favoráveis no ruído térmico. Contudo, o ato de medir o mercado e reconfigurar a posição impõe uma taxa de apagamento de informação (Princípio de Landauer). Esta dissipação materializa-se na fricção empírica não conservativa $\gamma_{\text{Landauer}}$ (*bid-ask spread* e comissões):

$$
 capital_{t+\Delta t} = capital_t \cdot \left( 1 + \text{PnL}_t - \gamma_{\text{Landauer}} \right)
$$

### 3.3. Relaxação para a Distribuição de Boltzmann-Gibbs
Em conformidade com a formulação de Yakovenko & Rosser (2009), a presença de um mecanismo dissipativo ($\gamma_{\text{Landauer}} > 0$) num sistema fechado de trocas força a conservação estocástica a relaxar a distribuição de capital do ensamble de agentes $P(E)$ para uma distribuição exponencial de Boltzmann-Gibbs:

$$
P(E) \propto \exp\left(-\frac{E}{T_{\text{mercado}}}\right)
$$

Isto dita a ruína matemática quase-certa da densidade de agentes ao longo do tempo estocástico.

### 3.4. Modelação de Agentes via Modelo de Ising (Bornholdt, 2001)
As decisões do ensamble de agentes são modeladas como *spins* $S_i \in \{-1, +1\}$ num reticulado. A dinâmica de transição de Glauber é governada pelo campo local $h_i$:

$$
h_i = J M - \alpha S_i |M|
$$

$$
P(S_i \to +1) = \frac{1}{1 + \exp\left(-2\beta h_i\right)}
$$

onde $M = \frac{1}{N}\sum S_i$ é a magnetização global (sentimento do mercado), $J$ é a constante de acoplamento ferromagnético (imitação/manada) e $\alpha$ é o parâmetro antiferromagnético de reversão à média (medo da bolha). A dissipação de Landauer é aplicada exclusivamente quando ocorre a inversão do *spin* ($\Delta S_i \neq 0$).

---

## 4. Estrutura dos Parâmetros de Simulação

| Parâmetro | Significado Físico / Descrição | Valor Simulado |
| :--- | :--- | :--- |
| $S_0$ | Posição Inicial no Espaço de Estados | $171.32$ |
| $\mu$ | Coeficiente de Advecção (Drift) | $0.111338 \text{ / ano}$ |
| $\sigma$ | Coeficiente de Difusão (Temperatura/Volatilidade) | $0.137911 \text{ / ano}$ |
| $H$ | Expoente de Hurst (Dimensão Fractal / Memória) | $0.25 \mid 0.50 \mid 0.75$ |
| $T$ | Horizonte Temporal Macroestrutural | $1.0 \text{ ano}$ |
| $N_{\text{passos}}$ | Resolução Temporal Diária ($dt = T / 252$) | $252 \text{ iterações}$ |
| $N_{\text{simulações}}$ | Tamanho do Ensamble de Monte Carlo | $5\,000 \text{ trajetórias}$ |
| $dt_{\text{hf}}$ | Resolução Microscópica (1 Minuto de Negociação) | $1 / (252 \times 390)$ |
| $\gamma_{\text{Landauer}}$ | Fricção Termodinâmica Irreversível (Spread/Taxa) | $0.010\% \text{ a } 0.015\%$ |
| $J$ | Acoplamento Ferromagnético de Ising (Bornholdt) | $1.0$ |
| $\alpha$ | Parâmetro Antiferromagnético de Reversão de Bolha | $4.0$ |
| $\beta$ | Inverso da Temperatura do Mercado ($1/T$) | $0.8$ |

---

## 5. Mapeamento das Visualizações Científicas

O motor numérico `simulacao_mercado_2.py` exporta 15 figuras analíticas para a pasta `Gráficos/`:

1. `01_trajetorias_mercado.png`: Trajetórias de difusão normal e caminho médio esperado.
2. `02_distribuicao_final.png`: Densidade empírica de preços em $T=1$ vs. Curva Teórica Lognormal.
3. `03_distribuicao_retornos.png`: Histograma dos microestados diários e simetria Gaussiana.
4. `04_drawdowns_maximos.png`: Distribuição do risco extremo e Paradoxo Subdifusivo nos Drawdowns.
5. `05_probabilidade_lucro_tempo.png`: Evolução determinística da probabilidade $P(S_T > S_0)$ até 20 anos.
6. `06_sinal_vs_ruido.png`: Análise Log-Log do colapso termodinâmico e tempos críticos $t^*$.
7. `07_difusao_fracionaria.png`: Resposta da mesma partícula a choques térmicos sob 3 dimensões fractais.
8. `08_fuga_kramers.png`: Histograma dos Tempos de Primeira Passagem face aos limites absorventes.
9. `09_destino_particulas.png`: Assimetria no destino termodinâmico (Lucro vs. Perda vs. Sobrevivência).
10. `10_deslocamento_quadratico_medio.png`: Curvas de MSD em escala Log-Log e validação das leis de potência $t^{2H}$.
11. `11_autocorrelacao_microestados.png`: Coeficientes de autocorrelação lag-1 dos incrementos dos três regimes.
12. `12_entropia_shannon.png`: Degradação temporal da informação espacial (A Seta do Tempo).
13. `13_termodinamica_day_trading.png`: Distribuição de Boltzmann-Gibbs do capital sob fricção sintética.
14. `14_prova_empirica_SPY.png`: Validação empírica da ruína termodinâmica usando dados reais a 1 minuto do S&P 500.
15. `15_ising_bornholdt.png`: Emergência de bolhas por *spins* de agentes e o correspondente decaimento entrópico de capital.

---

## 6. Referências Científicas Base

1. **Yakovenko, V. M., & Rosser, J. B. (2009).** *Colloquium: Statistical mechanics of money, wealth, and income.* Reviews of Modern Physics, 81(4), 1703-1725. DOI: [10.1103/RevModPhys.81.1703](https://doi.org/10.1103/RevModPhys.81.1703)
2. **Fiedor, P. (2014).** *Frequency effects on predictability of stock returns.* IEEE Conference on Computational Intelligence for Financial Engineering & Economics (CIFEr), 257-264. DOI: [10.1109/CIFEr.2014.6924080](https://doi.org/10.1109/CIFEr.2014.6924080)
3. **Bornholdt, S. (2001).** *Expectation bubbles in a spin model of markets: a rough guide to volatility.* International Journal of Modern Physics C, 12(05), 667-674. DOI: [10.1142/S012918310100201X](https://doi.org/10.1142/S012918310100201X)
4. **Metzler, R., & Klafter, J. (2000).** *The random walk's guide to anomalous diffusion: a fractional dynamics approach.* Physics Reports, 339(1), 1-77. DOI: [10.1016/S0370-1573(00)00079-0](https://doi.org/10.1016/S0370-1573(00)00079-0)
5. **Patrício, P. (2026).** *Física Estatística Computacional.* Instituto Superior de Engenharia de Lisboa (ISEL).