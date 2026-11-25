# A Termodinâmica do Day Trading à Escala Microscópica: Limites Informacionais, Fricção de Landauer e Dinâmica Coletiva

## 1. Introdução e Objetivos

Este projeto aplica os princípios da **Mecânica Estatística**, da **Termodinâmica de Não Equilíbrio** e da **Teoria da Informação** para demonstrar a inviabilidade física da extração sistemática de capital no *day trading*.

A investigação articula uma linha de base macroscópica com três provas microscópicas e computacionais:

1. **Enquadramento Macroscópico (Linha de Base — `VWCE.DE`):** Modelação da evolução do preço do fundo cotado *Vanguard FTSE All-World* (`VWCE.DE`) via Movimento Browniano Geométrico (GBM), opondo a deriva advectiva determinística ao envelope de agitação térmica e determinando o tempo crítico $t^{\ast} \approx 1.8\text{ anos}$ abaixo do qual o ruído domina o sinal. O motor numérico inclui ainda uma extensão exploratória para difusão anómala (Movimento Browniano Fracionário, fBM), Problema de Fuga de Kramers e Entropia de Shannon.
2. **Microestrutura de Alta Frequência e Dissipação de Landauer (`NVDA`):** Análise do limite intradiário ao minuto ($\Delta t \to 0$) em séries sintéticas e dados reais da ação **NVIDIA (`NVDA`)**. Demonstra-se que a captura de flutuações térmicas atua como um Demónio de Maxwell sujeito a uma dissipação irreversível análoga ao **Princípio de Landauer** ($\gamma_L$), estabelecendo o limiar crítico de acerto ($p^{\ast} = 71.3\%$) pela termodinâmica de fluxo contínuo de informação (Horowitz & Esposito, 2014) e provando a **quebra de ergodicidade** sob alavancagem CFD ($L = 5\times$).
3. **Espectro Multiescala Simbólico (`NVDA`):** Quantificação da previsibilidade intradiária entre $1$ e $60\text{ minutos}$ através de discretização em $K = 4$ quartis equiprováveis e da taxa de entropia condicional normalizada $h(\Delta t)/H_{\max}$ (Fiedor, 2014).
4. **Dinâmica Coletiva de Agentes (Modelo de Ising 2D de Bornholdt):** Simulação de $N = 4\,900$ agentes numa rede periódica $70 \times 70$ com atualização assíncrona de Glauber (Bornholdt, 2001) e câmara de compensação de soma nula ponderada pelo capital, demonstrando que, mesmo sob bolhas especulativas endógenas, a rotação de posições drena o capital coletivo para uma **distribuição assimétrica tipo Gamma com cauda exponencial** (Yakovenko & Rosser, 2009).

---

## 2. Enquadramento Macroscópico: Difusão Normal e Tempo Crítico

### 2.1. Equação de Langevin Multiplicativa (`VWCE.DE`)

Calibrando os parâmetros históricos do ETF `VWCE.DE` via `yfinance`, modela-se o preço $S_t$ pela Equação Diferencial Estocástica de Langevin do Movimento Browniano Geométrico (GBM):

$$
dS_t = \mu S_t\,dt + \sigma S_t\,dW_t
$$

onde $\mu = 0.111338\text{ ano}^{-1}$ é o coeficiente de advecção (*drift*), $\sigma = 0.137911\text{ ano}^{-1/2}$ é a volatilidade estocástica (associada à difusão $D = \sigma^2/2$ e à temperatura efetiva do banho térmico) e $dW_t$ é o incremento de Wiener padrão ($\mathbb{E}[(dW_t)^2] = dt$). Pelo lema de Itô aplicado a $\ln S_t$, obtém-se a solução analítica exata a partir de $S_0 = 171.32$:

$$
S_t = S_0 \exp \left[ \left(\mu - \frac{1}{2}\sigma^2\right)t + \sigma W_t \right]
$$

A correção estocástica $-\frac{1}{2}\sigma^2 t$ distingue o crescimento da média do *ensemble* ($\mathbb{E}[S_t] = S_0 e^{\mu t}$) da taxa logarítmica típica de uma realização individual em processos multiplicativos.

### 2.2. Tempo Crítico de Transição ($t^{\ast}$)

Definindo a deriva efetiva típica $a = \left\lvert \mu - \frac{1}{2}\sigma^2 \right\rvert \approx 0.1018\text{ ano}^{-1}$, a igualdade entre a deslocação advectiva acumulada e o envelope de ruído difusivo define o tempo crítico $t^{\ast}$:

$$
a t^{\ast} = \sigma \sqrt{t^{\ast}} \implies t^{\ast} = \left( \frac{\sigma}{a} \right)^2 \approx 1.8\text{ anos}
$$

Para horizontes $t \ll t^{\ast}$, o envelope estocástico $\sigma\sqrt{t}$ domina integralmente a componente determinística $at$, tornando o sinal advectivo indiscernível das flutuações térmicas.

### 2.3. Extensão Computacional: Difusão Anómala, Kramers e Entropia

Complementarmente à linha de base normal ($H = 0.50$), o motor `simulacao_mercado.py` implementa o Movimento Browniano Fracionário (fBM) via decomposição de Cholesky para três regimes de memória ($H \in \{0.25, 0.50, 0.75\}$):

* **Deslocamento Quadrático Médio (MSD):** Escala segundo a lei de potência $\langle x^2(t) \rangle \propto t^{2H}$ (subdifusão viscosa para $H = 0.25$ com autocorrelação negativa; difusão normal de Markov para $H = 0.50$; superdifusão balística para $H = 0.75$ com autocorrelação positiva).
* **Problema de Fuga de Kramers:** Análise dos tempos de primeira passagem face a barreiras absorventes assimétricas ($+30\%$ lucro e $-20\%$ perda).
* **Seta do Tempo (Entropia de Shannon):** Degradação temporal da informação espacial quantificada por $\mathcal{H}(X) = -\sum_i P(x_i) \log_2 P(x_i)$.

---

## 3. Microestrutura de Alta Frequência e Termodinâmica da Informação

### 3.1. Colapso Sinal-Ruído ($\Delta t \to 0$) e Fricção de Landauer

Na escala intradiária ao minuto ($\Delta t = 1\text{ min}$, $dt_{\text{hf}} = 1/(252 \times 390)\text{ anos}$), a razão entre deriva efetiva $a$ e ruído térmico $\sigma$ anula-se segundo $\sqrt{\Delta t}$:

$$
\lim_{\Delta t \to 0} \frac{\text{Sinal}}{\text{Ruído}} = \lim_{\Delta t \to 0} \frac{a \Delta t}{\sigma \sqrt{\Delta t}} = \lim_{\Delta t \to 0} \frac{a}{\sigma}\sqrt{\Delta t} = 0
$$

Neste limite, o operador atua como um Demónio de Maxwell que observa continuamente o mercado para extrair trabalho das flutuações. Em analogia operacional com o **Princípio de Landauer** (dissipação mínima irreversível $k_B T \ln 2$ por bit apagado), cada ciclo de negociação dissipa capital segundo o coeficiente de fricção $\gamma_L$ por unidade nocional (agregando *bid-ask spread*, *slippage* e comissões). Para alavancagem $L$, retorno relativo $r_{\Delta t}$ e direção escolhida $\hat{s}_t \in \{-1, +1\}$ (retorno capturado $R_t = \hat{s}_t r_{\Delta t}$), o capital evolui segundo:

$$
C_{t+\Delta t} = C_t \left[ 1 + L\left(R_t - \gamma_L\right) \right]
$$

Simulando $N = 5\,000$ agentes com capital inicial $E_0 = 1\,000$ ($L = 1$) durante 5 dias úteis:
* **Série Sintética ($1\,949$ passos ao minuto, $\gamma_L = 0.015\%$):** Dissipação média de **$253.4$ unidades** ($1\,000 \to 746.6$).
* **Prova Empírica `NVDA` ($N_{\text{emp}} = 1\,849$ passos após filtragem de saltos $> 1.5\%$, $\gamma_L = 0.040\%$):** Dissipação média de **$522.7$ unidades** ($1\,000 \to 477.3$).

### 3.2. Limite de Informação Contínua (Horowitz–Esposito) e Quebra de Ergodicidade

Pela termodinâmica com fluxo contínuo de informação de Horowitz & Esposito (2014), a extração líquida de trabalho exige que o fluxo de informação mútua compense a dissipação entrópica ($-\dot{\mathcal{S}}_r^Y \le \dot{\mathcal{I}}$). Como retorno e fricção incidem sobre a mesma exposição nocional $L C_t$, a alavancagem $L$ cancela-se, fixando o **limiar crítico invariante** de precisão $p^{\ast}(\Delta t)$:

$$
(2p - 1)\,\mathbb{E}\left[\lvert r_{\Delta t} \rvert\right] > \gamma_L \implies p^{\ast}(\Delta t) = \frac{1}{2} + \frac{\gamma_L}{2\,\mathbb{E}\left[\lvert r_{\Delta t} \rvert\right]}
$$

* **Derrota abaixo de $p^{\ast}$:** Nos dados da `NVDA` a 1 minuto ($\mathbb{E}[|r_{1\text{min}}|] \approx 0.094\%$), obtém-se **$p^{\ast} = 71.3\%$**. Sob alavancagem regulada de CFDs sobre ações ($L = 5\times$), todos os operadores abaixo deste limiar decaem ($p = 50\% \to \approx 24$, $p = 60\% \to \approx 135$ e $p = 70\% \to \approx 770 < E_0$).
* **Quebra de Ergodicidade ($p = 75\% > p^{\ast}$, $L = 5\times$):** Mesmo com vantagem informacional superior ao limiar crítico, o arrasto geométrico da variância ($\frac{1}{2} L^2 \sigma_{\text{hf}}^2 t \approx 0.033$) penaliza o crescimento temporal típico face à média do *ensemble*: o agente permanece em perda durante mais de três sessões ($t \le 1\,250\text{ min}$, percentil $10\%$ em $\approx 600$), encerrando com média de $\approx 1\,880$ contra uma mediana de $\approx 1\,830$ ($\sim 2.7\%$ abaixo, divergindo exponencialmente a prazo).

### 3.3. Espectro Multiescala Simbólico na `NVDA` (Fiedor, 2014)

Restringindo a amostra aos retornos intradiários contínuos ($|r_{1\text{min}}| < 0.25\%$, onde $\mathbb{E}[|r_{1\text{min}}|] \approx 0.072\%$ eleva o limiar a 1 minuto para $p^{\ast} \approx 77.9\%$) e discretizando os retornos em $K = 4$ quartis equiprováveis para $\Delta t \in \{1, 2, 3, 5, 10, 15, 30, 60\}\text{ min}$, avalia-se a previsibilidade de primeira ordem pela taxa de entropia condicional normalizada:

$$
\frac{h(\Delta t)}{H_{\max}} = \frac{\mathcal{H}(X_t \mid X_{t-1})}{\log_2 K} = \frac{\mathcal{H}(X_t, X_{t-1}) - \mathcal{H}(X_{t-1})}{\log_2 K}
$$

A $1\text{ min}$, $h/H_{\max} \approx 0.996$ ($H_{\max} = \log_2 4 = 2\text{ bits}$), confirmando ausência de memória explorável de curto prazo. A entropia permanece superior a $0.93$ até aos $30\text{ min}$ ($p^{\ast} \approx 55.1\%$), descendo aos $60\text{ min}$ ($p^{\ast} \approx 53.6\%$) devido ao enviesamento negativo de amostra finita inerente aos estimadores *plug-in* em matrizes de transição esparsas ($N_{\text{bl}} \approx 31$ transições para $K^2 = 16$ células).

---

## 4. Dinâmica Coletiva: Modelo de Ising 2D Assíncrono (Bornholdt, 2001)

Para testar se bolhas especulativas endógenas contornam os limites individuais, modela-se uma rede quadrada periódica $70 \times 70$ ($N = 4\,900$ agentes, $1\,000$ passos, capital inicial $E_0 = 1\,000$) com atualização assíncrona de Glauber ($30\%$ da rede por passo) a temperatura inversa $\beta = 0.54$ (regime subcrítico $T < T_c$, acima do ponto crítico de Onsager $\beta_c = \frac{1}{2}\ln(1+\sqrt{2}) \approx 0.4407$):

$$
h_{i,j}(t) = J \sum_{\langle k,l \rangle} S_{k,l}(t) - \alpha S_{i,j}(t) \lvert M_t \rvert, \qquad P(S_{i,j} \to +1) = \frac{1}{1 + \exp\left(-2\beta h_{i,j}(t)\right)}
$$

onde $J = 1.0$ é o acoplamento ferromagnético local (imitação entre vizinhos), $\alpha = 10.0$ é o termo antiferromagnético global (aversão a bolhas) e $M_t = \frac{1}{N}\sum_{i,j} S_{i,j}(t)$ é a magnetização instantânea.

* **Formação de Preços:** Formulação linearizada na variação de sentimento $\Delta M_{t+1} = M_{t+1} - M_t$ ($\kappa = 1.15$) com ruído térmico exógeno $\varepsilon_{t+1} \sim \mathcal{N}(0,1)$ ($\sigma_{\text{exo}} = 0.004$), gerando bolhas endógenas entre $171$ e $223$ unidades:

$$
r_{t+1} = \kappa \Delta M_{t+1} + \sigma_{\text{exo}} \varepsilon_{t+1}
$$

* **Câmara de Compensação e Dissipação na Rotação:** Com alavancagem $L_{\text{Ising}} = 3\times$, impõe-se conservação pré-custos ponderada pelo capital ($\overline{r}_{t+1}$) e aplica-se fricção dinâmica $\gamma(t) = \gamma_0 (1 + 3\lvert M_t \rvert)$ ($\gamma_0 = 0.03\%$) apenas aos agentes que invertem a posição ($\Delta S_{i,j}(t) \neq 0$):

$$
\overline{r}_{t+1} = r_{t+1} \frac{\sum_{i,j} C_{i,j}(t) S_{i,j}(t)}{\sum_{i,j} C_{i,j}(t)}, \qquad \rho_{i,j}(t+1) = S_{i,j}(t) r_{t+1} - \overline{r}_{t+1} - \gamma(t)\,\mathbb{I}_{\Delta S_{i,j}(t) \neq 0}
$$

$$
C_{i,j}(t+1) = \max\left(C_{i,j}(t)\left[1 + L_{\text{Ising}}\,\rho_{i,j}(t+1)\right],\, 0\right)
$$

A rotação de carteiras dissipa em média **$71.1$ unidades** ($1\,000 \to 928.9$), fazendo relaxar a distribuição de riqueza para um perfil assimétrico **tipo Gamma com cauda exponencial** e moda deficitária ($< E_0$).

---

## 5. Estrutura do Repositório e Parâmetros de Simulação

### Ficheiros Principais

* `simulacao_mercado.py`: Motor numérico completo em Python (Monte Carlo GBM/fBM, dissipação de Landauer sintética e empírica, quebras de ergodicidade, espectro multiescala simbólico e modelo de Ising 2D de Bornholdt).
* `nvda_5d_estavel.csv`: Série temporal intradiária ao minuto da ação `NVDA` (5 dias úteis) utilizada na validação empírica.
* `Gráficos/`: Diretório de saída para todas as visualizações exportadas a $300\text{ dpi}$.

### Parâmetros Calibrados e Simulados

| Parâmetro | Significado Físico / Descrição | Valor |
| :--- | :--- | :--- |
| $S_0$ | Cotação inicial de referência (`VWCE.DE`) | $171.32$ |
| $\mu$ | Coeficiente de advecção (*drift*) | $0.111338\text{ ano}^{-1}$ |
| $\sigma$ | Coeficiente de difusão / volatilidade | $0.137911\text{ ano}^{-1/2}$ |
| $a$ | Deriva efetiva típica ($\lvert \mu - \sigma^2/2 \rvert$) | $0.1018\text{ ano}^{-1}$ ($t^{\ast} \approx 1.8\text{ anos}$) |
| $H$ | Expoente de Hurst (linha de base normal e fBM) | $0.50$ ($0.25 \mid 0.50 \mid 0.75$) |
| $T, N_{\text{passos}}$ | Horizonte macroscópico e resolução diária | $1.0\text{ ano}$, $252\text{ sessões}$ |
| $N_{\text{simulações}}$ | Tamanho do *ensemble* de Monte Carlo | $5\,000\text{ trajetórias}$ |
| $dt_{\text{hf}}$ | Resolução intradiária ao minuto | $1 / (252 \times 390)\text{ anos}$ |
| $\gamma_L$ | Fricção de Landauer (sintética vs. `NVDA`) | $0.015\%$ (sint.) $\mid 0.040\%$ (`NVDA`) |
| $L_{\text{CFD}}$ | Alavancagem intradiária CFD sobre ações | $5.0$ ($5:1$) |
| $K$ | Alfabeto simbólico quantílico ($\Delta t \in [1, 60]\text{ min}$) | $4\text{ estados}$ |
| $L_{\text{grid}}$ | Rede periódica de Ising 2D (Bornholdt) | $70 \times 70$ ($4\,900\text{ agentes}$) |
| $J, \alpha, \beta$ | Acoplamento local, aversão global e temp. inversa | $J = 1.0$, $\alpha = 10.0$, $\beta = 0.54$ ($\beta_c \approx 0.4407$) |
| $\kappa, \sigma_{\text{exo}}$ | Sensibilidade ao fluxo $\Delta M$ e ruído exógeno | $\kappa = 1.15$, $\sigma_{\text{exo}} = 0.004$ |
| $L_{\text{Ising}}, \gamma_0$ | Alavancagem e fricção basal no modelo de Ising | $L_{\text{Ising}} = 3.0$ ($3\times$), $\gamma_0 = 0.03\%$ |

---

## 6. Mapeamento das Visualizações Científicas

O script `simulacao_mercado.py` separa os cálculos analíticos (Secção 3 do código) da renderização gráfica (Secção 4), gerando 19 ficheiros PNG na pasta `Gráficos/` (incluindo as 9 figuras integradas no artigo científico):

1. `01_trajetorias_mercado.png` *(Fig. 1 do artigo)*: Simulação de Monte Carlo do GBM ($N = 5\,000$, $T = 1.0\text{ ano}$) calibrada no `VWCE.DE`.
2. `02_distribuicao_final.png`: Densidade empírica de preços em $T = 1$ vs. curva teórica Lognormal.
3. `03_distribuicao_retornos.png`: Histograma dos retornos logarítmicos diários vs. distribuição Gaussiana.
4. `04_drawdowns_maximos.png`: Distribuição comparativa dos *drawdowns* máximos nos três regimes de Hurst.
5. `05_probabilidade_lucro_tempo.png`: Evolução da probabilidade $P(S_T > S_0)$ até $20\text{ anos}$.
6. `06_sinal_vs_ruido.png` *(Fig. 2 do artigo)*: Comparação log-log entre sinal advectivo ($at$) e ruído difusivo ($\sigma\sqrt{t}$), evidenciando $t^{\ast} = 1.8\text{ anos}$.
7. `07_difusao_fracionaria.png`: Trajetória comparativa da mesma partícula sob os regimes $H \in \{0.25, 0.50, 0.75\}$.
8. `08_fuga_kramers.png`: Histograma dos tempos de primeira passagem face às barreiras absorventes ($+30\% / -20\%$).
9. `09_destino_particulas.png`: Distribuição percentual de escape superior, escape inferior e sobrevivência no poço.
10. `10_deslocamento_quadratico_medio.png`: Curvas de MSD em escala log-log e validação das leis de potência $t^{2H}$.
11. `11_autocorrelacao_microestados.png`: Coeficientes de autocorrelação *lag-1* dos incrementos nos três regimes.
12. `12_entropia_shannon.png`: Evolução temporal da entropia de Shannon no *ensemble*.
13. `13_termodinamica_day_trading.png` *(Fig. 3 do artigo)*: Distribuição final de capital ($5\,000$ agentes, $E_0 = 1\,000$, $L = 1$) em 5 dias úteis sintéticos ($\gamma_L = 0.015\%$, dissipação média de $253.4$).
14. `14_prova_empirica_NVDA.png` *(Fig. 4 do artigo)*: Dissipação empírica de Landauer na ação `NVDA` ao minuto ($\gamma_L = 0.040\%$, dissipação média de $522.7$).
15. `15a_ising_preco.png` *(Fig. 8 do artigo)*: Série temporal do preço sintético gerado por *spins* no modelo de Ising 2D de Bornholdt ($70 \times 70$).
16. `15b_ising_capital.png` *(Fig. 9 do artigo)*: Distribuição final de capital no modelo de Ising 2D ($L_{\text{Ising}} = 3\times$, $\gamma_0 = 0.03\%$), convergindo para um perfil tipo Gamma com dissipação média de $71.1$.
17. `16a_demonio_derrota.png` *(Fig. 5 do artigo)*: Evolução do capital mediano na `NVDA` sob alavancagem CFD ($5:1$) para $p \in \{50\%, 60\%, 70\%, 75\%\}$ face ao limiar $p^{\ast} = 71.3\%$.
18. `16b_quebra_ergodicidade.png` *(Fig. 6 do artigo)*: Quebra de ergodicidade na `NVDA` para $p = 75\%$ (CFD $5:1$), confrontando média do *ensemble* ($\approx 1\,880$), mediana ($\approx 1\,830$) e banda $10\%\text{–}90\%$.
19. `17_espectro_multiescala_NVDA.png` *(Fig. 7 do artigo)*: Espectro multiescala da `NVDA` ($1\text{ a }60\text{ min}$), confrontando a taxa de entropia simbólica $h(\Delta t)/H_{\max}$ ($K = 4$) com o limiar crítico $p^{\ast}(\Delta t)$.

---

## 7. Referências Científicas

1. **Fiedor, P. (2014).** *Frequency effects on predictability of stock returns.* In Proceedings of the IEEE Conference on Computational Intelligence for Financial Engineering & Economics (CIFEr), London, U.K., pp. 247–254. DOI: [10.1109/CIFEr.2014.6924080](https://doi.org/10.1109/CIFEr.2014.6924080)
2. **Bornholdt, S. (2001).** *Expectation bubbles in a spin model of markets: Intermittency from frustration across scales.* International Journal of Modern Physics C, 12(05), 667–674. DOI: [10.1142/S012918310100201X](https://doi.org/10.1142/S012918310100201X)
3. **Yakovenko, V. M., & Rosser, J. B., Jr. (2009).** *Colloquium: Statistical mechanics of money, wealth, and income.* Reviews of Modern Physics, 81(4), 1703–1725. DOI: [10.1103/RevModPhys.81.1703](https://doi.org/10.1103/RevModPhys.81.1703)
4. **Horowitz, J. M., & Esposito, M. (2014).** *Thermodynamics with continuous information flow.* Physical Review X, 4(3), 031015. DOI: [10.1103/PhysRevX.4.031015](https://doi.org/10.1103/PhysRevX.4.031015)
5. **Patrício, P. (2026).** *Física Estatística Computacional* (Apontamentos da Unidade Curricular). Instituto Superior de Engenharia de Lisboa (ISEL), Lisboa.