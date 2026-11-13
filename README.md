# A Termodinâmica do Day Trading e Dinâmica de Sistemas Estocásticos: Da Difusão Anómala à Microestrutura de Mercado

## 1. Introdução e Objetivos

Este projeto investiga a aplicação dos princípios da **Mecânica Estatística**, da **Teoria da Informação** e da **Termodinâmica de Não-Equilíbrio** à modelação de mercados financeiros como sistemas estocásticos complexos.

A investigação desdobra-se em duas escalas fundamentais:

1. **Macroestrutura e Difusão Anómala (Fase 1):** Modelação da quebra da hipótese de Markov através do Movimento Browniano Fracionário (fBM), analisando o impacto do atrito viscoso (subdifusão) e da inércia (superdifusão) na geometria do espaço, no Problema de Fuga de Kramers e na Seta do Tempo (Entropia de Shannon).
2. **Microestrutura e Alta Frequência (Fase 2):** Demonstração da inviabilidade termodinâmica da extração de lucro em *day trading*. Analisa-se o colapso microscópico da razão sinal-ruído ($\Delta t \to 0$), a dissipação irreversível imposta pelo **Princípio de Landauer**, a relaxação da riqueza para a **Distribuição de Boltzmann-Gibbs**, a emergência de bolhas via **Modelo de Ising 2D Assíncrono** (Bornholdt, 2001), a derrota do Demónio de Maxwell clarividente por **quebra de ergodicidade** (Sagawa & Ueda, 2010) e a validação empírica multiescala com dados reais do S&P 500 (Fiedor, 2014).

---

## 2. Macroestrutura: Difusão Anómala e Memória Espacial

### 2.1. Equação de Langevin Generalizada

A evolução da variável de estado do preço $S_t$ é governada por uma Equação Diferencial Estocástica (SDE) fracionária:

$$
dS_t = \mu S_t dt + \sigma S_t dW_t^H
$$

onde $\mu$ representa o coeficiente de advecção (força determinística), $\sigma$ dita o coeficiente de difusão (temperatura do banho térmico) e $dW_t^H$ é o incremento de Wiener fracionário governado pelo expoente de Hurst ($H \in ]0,1[$). A solução analítica martingala do sistema é dada por:

$$
S_t = S_0 \exp \left( \mu t - \frac{1}{2}\sigma^2 t^{2H} + \sigma W_t^H \right)
$$

### 2.2. Regimes Termodinâmicos e Geometria do Espaço

O parâmetro de Hurst deforma a métrica espacial e define a autocorrelação microscópica dos incrementos:

* **Subdifusão ($H = 0.25$):** Autocorrelação negativa ($\approx -0.29$). O espaço exerce uma força elástica de restauro (viscosidade), gerando flutuações de alta frequência e elevando o risco intra-anual (*Paradoxo do Atrito Subdifusivo*).
* **Difusão Normal ($H = 0.50$):** Passeio aleatório de Markov sem memória (ortogonalidade estocástica), onde a variância escala linearmente com o tempo.
* **Superdifusão ($H = 0.75$):** Autocorrelação positiva ($\approx +0.37$). Domínio da inércia cinética e do efeito de manada, gerando trajetórias balísticas.

### 2.3. Tempo Crítico de Transição ($t^{\ast}$)

A transição entre o domínio estocástico (ruído) e o domínio determinístico (sinal advectivo $\mu_{\text{efetivo}} = \lvert \mu - \frac{1}{2}\sigma^2 \rvert$) dita o tempo crítico $t^{\ast}$:

$$
\mu_{\text{efetivo}} \cdot t^{\ast} = \sigma (t^{\ast})^H \implies t^{\ast} = \left( \frac{\sigma}{\mu_{\text{efetivo}}} \right)^{\frac{1}{1-H}}
$$

### 2.4. Deslocamento Quadrático Médio (MSD), Kramers e Entropia

* **Deslocamento Quadrático Médio (MSD):** A variância estocástica obedece à lei de potência $\langle x^2(t) \rangle \propto t^{2H}$.
* **Fuga de Kramers:** Análise dos tempos de primeira passagem perante barreiras de potencial assimétricas ($+30\%$ lucro e $-20\%$ perda). O atrito subdifusivo provoca colisões prematuras e minimiza a taxa de sobrevivência no poço de potencial.
* **Seta do Tempo (Entropia de Shannon):** A degradação da informação espacial ao longo do tempo é quantificada por:

$$
H(X) = -\sum_{i} P(x_i) \log_2 P(x_i)
$$

---

## 3. Microestrutura: Termodinâmica de Alta Frequência e Day Trading

### 3.1. O Colapso Sinal-Ruído ($\Delta t \to 0$)

Na resolução microscópica (escala intradiária de 1 minuto, $\Delta t \approx 2.4 \times 10^{-6}$ anos), a magnitude do sinal advectivo ($\mu \Delta t$) colapsa perante a escala da perturbação térmica ($\sigma \sqrt{\Delta t}$):

$$
\lim_{\Delta t \to 0} \frac{\text{Sinal}}{\text{Ruído}} = \lim_{\Delta t \to 0} \frac{\mu \Delta t}{\sigma \sqrt{\Delta t}} = 0
$$

O mercado converge localmente para ruído estocástico puro, anulando qualquer capacidade de extração determinística de informação.

### 3.2. O Demónio de Maxwell e o Princípio de Landauer

O operador de alta frequência atua analogamente ao Demónio de Maxwell, tentando selecionar microestados favoráveis no ruído térmico. Contudo, o ato de medir o mercado e reconfigurar a posição impõe uma taxa irreversível de apagamento de informação (Princípio de Landauer). Esta dissipação materializa-se na fricção empírica não conservativa $\gamma_{\text{Landauer}}$ (*bid-ask spread* e comissões):

$$
C_{t+\Delta t} = C_t \cdot \left( 1 + \text{PnL}_t - \gamma_{\text{Landauer}} \right)
$$

### 3.3. Relaxação para a Distribuição de Boltzmann-Gibbs

Em conformidade com a formulação de Yakovenko & Rosser (2009), a presença de um mecanismo dissipativo ($\gamma_{\text{Landauer}} \gt 0$) num sistema fechado de trocas força a conservação estocástica a relaxar a distribuição de capital do ensamble de agentes $P(E)$ para uma distribuição exponencial de Boltzmann-Gibbs:

$$
P(E) \propto \exp\left(-\frac{E}{T_{\text{mercado}}}\right)
$$

### 3.4. Modelação de Agentes via Modelo de Ising 2D Assíncrono (Bornholdt, 2001)

As decisões de $N = 4\,900$ agentes numa rede bidimensional periódica ($70 \times 70$) são modeladas como *spins* binários em $\lbrace -1, +1 \rbrace$, governados por atualização assíncrona de Glauber sob o campo local $h_{i,j}$:

$$
h_{i,j}(t) = J \sum_{\langle k,l \rangle} S_{k,l}(t) - \alpha S_{i,j}(t) \lvert M_t \rvert
$$

$$
P(S_{i,j} \to +1) = \frac{1}{1 + \exp\left(-2\beta h_{i,j}\right)}
$$

* **Fluxo de Ordens e Dinâmica de Preços:** O acoplamento ferromagnético local entre vizinhos ($J$) gera nucleação de bolhas em manada, enquanto a força contrariadora global ($\alpha$) desencadeia inversões quando o sentimento líquido $|M|$ atinge extremos. O retorno responde ao fluxo líquido de ordens ($\Delta M_t = M_t - M_{t-1}$) e ao ruído térmico exógeno:

$$
r_t = \kappa_{\text{fluxo}} \Delta M_t + \sigma_{\text{exo}} \varepsilon_t
$$

* **Câmara de Compensação e Atrito Dinâmico:** Antes das comissões, as trocas obedecem à conservação de soma nula ponderada pelo capital (Yakovenko). A dissipação de Landauer incide exclusivamente sobre os agentes que invertem a posição ($\Delta S \neq 0$), com o *spread* a alargar dinamicamente em regimes de pânico:

$$
\epsilon(t) = \epsilon_0 \left( 1 + \gamma_{\text{liq}} \lvert M_t \rvert \right)
$$

### 3.5. Demónio de Maxwell Clarividente e Quebra de Ergodicidade (Sagawa–Ueda)

Generalizando a Segunda Lei para sistemas com retroalimentação informacional (Sagawa & Ueda, 2010), mesmo um operador dotado de capacidade preditiva real ($p \gt 0.50$) enfrenta um limiar termodinâmico crítico imposto pelo piso mínimo do *spread* ($\epsilon$):

$$
p^{\ast}(\Delta t) = \frac{1}{2} + \frac{\epsilon}{2\,\mathbb{E}\left[\lvert r_{\Delta t} \rvert\right]}
$$

Nos dados reais de 1 minuto do S&P 500, este limiar exige uma precisão mínima de $p^{\ast} \approx 67.8\%$. Adicionalmente, sob alavancagem típica de derivados intradiários ($L = 20$), ocorre **quebra de ergodicidade**: o arrasto geométrico da variância ($\frac{1}{2} L^2 \sigma^2 t$) separa a média do ensamble do destino típico (mediana), conduzindo à ruína multiplicativa da maioria das trajetórias individuais.

### 3.6. Espectro Multiescala Empírico no S&P 500 (Fiedor, 2014)

Seguindo a metodologia de dinâmica simbólica de Fiedor (2014), filtram-se os saltos noturnos dos dados intradiários do S&P 500 e discretizam-se os retornos em $K = 4$ estados quantílicos equiprováveis através de múltiplas janelas temporais ($\Delta t \in \lbrace 1, 2, 3, 5, 10, 15, 30, 60 \rbrace$ minutos). A taxa de entropia condicional normalizada é dada por:

$$
\frac{h(\Delta t)}{H_{\max}} = \frac{H(X_t, X_{t-1}) - H(X_{t-1})}{\log_2 K}
$$

Demonstra-se empiricamente que $\lim_{\Delta t \to 0} h(\Delta t)/H_{\max} \to 1$, confirmando a convergência para a imprevisibilidade máxima precisamente na escala onde o limiar crítico $p^{\ast}(\Delta t)$ atinge o seu máximo.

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
| $L_{\text{grid}}$ | Dimensão da Rede Periódica de Ising 2D | $70 \times 70$ ($4\,900$ agentes) |
| $J$ | Acoplamento Ferromagnético Local de Ising | $1.0$ |
| $\alpha$ | Parâmetro Antiferromagnético Global de Reversão | $10.0$ |
| $\beta$ | Inverso da Temperatura do Mercado ($1/T$) | $0.54$ |
| $\kappa_{\text{fluxo}}$ | Sensibilidade do Preço ao Fluxo de Ordens ($\Delta M$) | $1.15$ |
| $L_{\text{CFD}}$ | Alavancagem Intradiária (Análise de Ergodicidade) | $20.0$ ($20:1$) |
| $K$ | Alfabeto Simbólico Quantílico (Entropia Multiescala) | $4 \text{ estados}$ |

---

## 5. Mapeamento das Visualizações Científicas

O motor numérico `simulacao_mercado.py` separa rigorosamente os cálculos analíticos (Secção 3) da renderização gráfica (Secção 4), exportando 17 figuras para a pasta `Gráficos/`:

1. `01_trajetorias_mercado.png`: Trajetórias de difusão normal e caminho médio esperado.
2. `02_distribuicao_final.png`: Densidade empírica de preços em $T=1$ vs. Curva Teórica Lognormal.
3. `03_distribuicao_retornos.png`: Histograma dos microestados diários e simetria Gaussiana.
4. `04_drawdowns_maximos.png`: Distribuição do risco extremo e Paradoxo Subdifusivo nos Drawdowns.
5. `05_probabilidade_lucro_tempo.png`: Evolução determinística da probabilidade $P(S_T \gt S_0)$ até 20 anos.
6. `06_sinal_vs_ruido.png`: Análise Log-Log do colapso termodinâmico e tempos críticos $t^{\ast}$.
7. `07_difusao_fracionaria.png`: Resposta da mesma partícula a choques térmicos sob 3 dimensões fractais.
8. `08_fuga_kramers.png`: Histograma dos Tempos de Primeira Passagem face aos limites absorventes.
9. `09_destino_particulas.png`: Assimetria no destino termodinâmico (Lucro vs. Perda vs. Sobrevivência).
10. `10_deslocamento_quadratico_medio.png`: Curvas de MSD em escala Log-Log e validação das leis de potência $t^{2H}$.
11. `11_autocorrelacao_microestados.png`: Coeficientes de autocorrelação lag-1 dos incrementos dos três regimes.
12. `12_entropia_shannon.png`: Degradação temporal da informação espacial (A Seta do Tempo).
13. `13_termodinamica_day_trading.png`: Distribuição de Boltzmann-Gibbs do capital sob fricção sintética.
14. `14_prova_empirica_SPY.png`: Validação empírica da ruína termodinâmica usando dados reais a 1 minuto do S&P 500.
15. `15_ising_bornholdt.png`: Emergência de bolhas por *spins* 2D de agentes e decaimento entrópico para Boltzmann-Gibbs.
16. `16_demonio_clarividente_ergodicidade.png`: Derrota do Demónio de Maxwell com vantagem preditiva ($p \lt p^{\ast}$) e quebra de ergodicidade sob alavancagem CFD ($20:1$).
17. `17_espectro_multiescala_SPY.png`: Taxa de entropia simbólica normalizada $h(\Delta t)/H_{\max}$ e precisão crítica exigida $p^{\ast}(\Delta t)$ nos dados reais do S&P 500.

---

## 6. Referências Científicas Base

1. **Yakovenko, V. M., & Rosser, J. B. (2009).** *Colloquium: Statistical mechanics of money, wealth, and income.* Reviews of Modern Physics, 81(4), 1703–1725. DOI: [10.1103/RevModPhys.81.1703](https://doi.org/10.1103/RevModPhys.81.1703)
2. **Fiedor, P. (2014).** *Frequency effects on predictability of stock returns.* IEEE Conference on Computational Intelligence for Financial Engineering & Economics (CIFEr), 257–264. DOI: [10.1109/CIFEr.2014.6924080](https://doi.org/10.1109/CIFEr.2014.6924080)
3. **Bornholdt, S. (2001).** *Expectation bubbles in a spin model of markets: a rough guide to volatility.* International Journal of Modern Physics C, 12(05), 667–674. DOI: [10.1142/S012918310100201X](https://doi.org/10.1142/S012918310100201X)
4. **Horowitz, J. M., & Esposito, M. (2014).** *Thermodynamics with Continuous Information Flow.* Physical Review X, 4(3), 031015. DOI: [10.1103/PhysRevX.4.031015](https://doi.org/10.1103/PhysRevX.4.031015)
5. **Patrício, P. (2026).** *Física Estatística Computacional.* Instituto Superior de Engenharia de Lisboa (ISEL).