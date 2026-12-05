# A Termodinâmica do Day Trading à Escala Microscópica: Limites Informacionais, Fricção de Landauer e Dinâmica Coletiva

## 1. Introdução e Objetivos

Este projeto aplica os princípios da **Mecânica Estatística**, da **Termodinâmica de Não Equilíbrio** e da **Teoria da Informação** para demonstrar a inviabilidade física da extração sistemática de capital no *day trading*.

A investigação articula uma linha de base macroscópica com três provas microscópicas e computacionais:

1. **Enquadramento Macroscópico (Linha de Base — `VWCE.DE`):** Modelação da evolução do preço do fundo cotado *Vanguard FTSE All-World* (`VWCE.DE`) via Movimento Browniano Geométrico (GBM), opondo a deriva advectiva determinística ao envelope de agitação térmica e determinando o tempo crítico $t^{\ast} \approx 1.8\text{ anos}$ abaixo do qual o ruído domina o sinal. O motor numérico inclui ainda uma extensão exploratória para difusão anómala (Movimento Browniano Fracionário, fBM), Problema de Fuga de Kramers e Entropia de Shannon.
2. **Microestrutura de Alta Frequência e Dissipação de Landauer (`NVDA`):** Análise do limite intradiário ao minuto ($\Delta t \to 0$) em séries sintéticas calibradas e dados reais da ação **NVIDIA (`NVDA`)**. Demonstra-se que a captura de flutuações térmicas atua como um Demónio de Maxwell sujeito a uma dissipação irreversível análoga ao **Princípio de Landauer** ($\gamma_L$), estabelecendo o limiar crítico de acerto ($p^{\ast} \approx 71.3\%$) pela termodinâmica da informação para ciclos de retroalimentação (Parrondo *et al.*, 2015) e provando a **quebra de ergodicidade** sob alavancagem CFD ($L = 5\times$, Peters & Klein, 2013).
3. **Espectro Multiescala Simbólico (`NVDA`):** Quantificação da previsibilidade intradiária entre $1$ e $60\text{ minutos}$ através de discretização em $K = 4$ quartis equiprováveis e da taxa de entropia condicional normalizada $h(\Delta t)/H_{\max}$ (Fiedor, 2014).
4. **Dinâmica Coletiva de Agentes (Modelo de Ising 2D de Bornholdt):** Simulação de $N = 4900$ agentes numa rede periódica $70 \times 70$ com atualização assíncrona de Glauber (Bornholdt, 2001) e câmara de compensação de soma nula ponderada pelo capital, demonstrando que, mesmo sob bolhas especulativas endógenas, a rotação de posições drena o capital coletivo para uma **distribuição assimétrica tipo Gamma com cauda exponencial** (Yakovenko & Rosser, 2009).

---

## 2. Enquadramento Macroscópico: Difusão Normal e Tempo Crítico

### 2.1. Equação de Langevin Multiplicativa (`VWCE.DE`)

Calibrando os parâmetros históricos do ETF `VWCE.DE` (série diária de 5 anos do Yahoo! Finance via `yfinance`), modela-se o preço $S_t$ pela Equação Diferencial Estocástica de Langevin do Movimento Browniano Geométrico (GBM):

$$
dS_t = \mu S_t\,dt + \sigma S_t\,dW_t
$$

onde $\mu = 0.111338\text{ ano}^{-1}$ é o coeficiente de advecção (*drift*), $\sigma = 0.137911\text{ ano}^{-1/2}$ é a volatilidade estocástica (associada à difusão $D = \sigma^2/2$ e à temperatura efetiva do banho térmico) e $dW_t$ é o incremento de Wiener padrão ($\mathbb{E}[(dW_t)^2] = dt$). Pelo lema de Itô aplicado a $\ln S_t$, obtém-se a solução analítica exata a partir de $S_0 = 171.32\text{ EUR}$:

$$
S_t = S_0 \exp \left[ \left(\mu - \frac{1}{2}\sigma^2\right)t + \sigma W_t \right]
$$

A correção estocástica $-\frac{1}{2}\sigma^2 t$ distingue a taxa da média do *ensemble* ($\langle g \rangle = \mu$, $\mathbb{E}[S_t] = S_0 e^{\mu t}$) da taxa temporal típica de uma realização individual ($\bar{g} = \mu - \frac{1}{2}\sigma^2$), manifestando quebra de ergodicidade multiplicativa (Peters & Klein, 2013).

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

Simulando $N = 5000$ agentes sem vantagem informacional ($p = 0.50$, $E_0 = 1000$, $L = 1$) com fricção realista $\gamma_L = 0.040\%$ durante 5 dias úteis ($N_{\text{emp}} = 1845$ passos ao minuto após filtragem de saltos noturnos $\lvert r \rvert > 1.5\%$):
* **GBM Sintético Calibrado na `NVDA`:** Dissipação média de **$522.2$ unidades** ($1000 \to 477.8$).
* **Prova Empírica `NVDA`:** Dissipação média de **$522.7$ unidades** ($1000 \to 477.3$).

### 3.2. Limite Informacional (Parrondo *et al.*) e Quebra de Ergodicidade

Pela Segunda Lei para ciclos discretos de retroalimentação de Parrondo *et al.* (2015), o trabalho médio extraível é limitado pela informação mútua adquirida ($-W \le k_B T\,I(X;M)$, com $I(U;V) = \mathcal{H}(U) - \mathcal{H}(U \mid V)$). Como retorno e fricção incidem sobre a mesma exposição nocional $L C_t$, a alavancagem $L$ cancela-se, fixando o **limiar crítico invariante** de precisão $p^{\ast}(\Delta t)$:

$$
(2p - 1)\,\mathbb{E}\left[\lvert r_{\Delta t} \rvert\right] > \gamma_L \implies p^{\ast}(\Delta t) = \frac{1}{2} + \frac{\gamma_L}{2\,\mathbb{E}\left[\lvert r_{\Delta t} \rvert\right]}
$$

* **Derrota abaixo de $p^{\ast}$:** Nos dados da `NVDA` a 1 minuto ($\mathbb{E}[\lvert r_{1\text{min}} \rvert] = 0.094\%$), obtém-se **$p^{\ast} \approx 71.3\%$**, o que exige uma informação mútua binária mínima de $I(p^{\ast}) \approx 0.135\text{ bits/min}$. Sob alavancagem regulada de CFDs sobre ações ($L = 5\times$), todos os operadores abaixo deste limiar decaem ($p = 50\% \to \approx 24$, $p = 60\% \to \approx 135$ e $p = 70\% \to \approx 770 < E_0$).
* **Quebra de Ergodicidade ($p = 75\% > p^{\ast}$, $L = 5\times$):** Mesmo com vantagem informacional superior ao limiar crítico, o arrasto geométrico da variância ($\frac{1}{2} L^2 \sigma_{\text{hf}}^2 t \approx 0.033$ numa semana) penaliza o crescimento temporal típico face à média do *ensemble* (Peters & Klein, 2013): o agente permanece em perda durante mais de três sessões ($t \lesssim 1250\text{ min}$, recuando para $\approx 710$ e percentil $10\%$ em $\approx 600$), encerrando com média de $\approx 1880$ contra uma mediana de $\approx 1830$ ($\sim 2.7\%$ abaixo, divergindo exponencialmente a prazo).

### 3.3. Espectro Multiescala Simbólico na `NVDA` (Fiedor, 2014)

Utilizando a série intradiária filtrada ($\lvert r \rvert < 1.5\%$, $N_{\text{emp}} = 1845$) e discretizando os retornos em $K = 4$ quartis equiprováveis para $\Delta t \in \{1, 2, 3, 5, 10, 15, 30, 60\}\text{ min}$, avalia-se a previsibilidade de primeira ordem pela taxa de entropia condicional normalizada:

$$
\frac{h(\Delta t)}{H_{\max}} = \frac{\mathcal{H}(X_t \mid X_{t-1})}{\log_2 K} = \frac{\mathcal{H}(X_t, X_{t-1}) - \mathcal{H}(X_{t-1})}{\log_2 K}
$$

A $1\text{ min}$, $h/H_{\max} \approx 0.988$ ($H_{\max} = \log_2 4 = 2\text{ bits}$), correspondendo a $I_{\text{emp}} \approx 0.023\text{ bits/min}$ — um **défice informacional de $5.8\times$** face aos $0.135\text{ bits/min}$ exigidos por $p^{\ast} \approx 71.3\%$. A entropia mantém-se próxima da unidade até aos $30\text{ min}$, descendo aos $60\text{ min}$ devido ao enviesamento negativo de amostra finita inerente aos estimadores *plug-in* em matrizes de transição esparsas ($K^2 = 16$ células).

---

## 4. Dinâmica Coletiva: Modelo de Ising 2D Assíncrono (Bornholdt, 2001)

Para testar se bolhas especulativas endógenas contornam os limites individuais, modela-se uma rede quadrada periódica $70 \times 70$ ($N = 4900$ agentes, $1000$ passos, capital inicial $E_0 = 1000$) com atualização assíncrona de Glauber ($30\%$ da rede por passo) a temperatura inversa $\beta = 0.54$ (regime subcrítico $T < T_c$, acima do ponto crítico de Onsager $\beta_c = \frac{1}{2}\ln(1+\sqrt{2}) \approx 0.4407$):

$$
h_{i,j}(t) = J \sum_{\langle k,l \rangle} S_{k,l}(t) - \alpha S_{i,j}(t) \lvert M_t \rvert, \qquad P(S_{i,j} \to +1) = \frac{1}{1 + \exp\left(-2\beta h_{i,j}(t)\right)}
$$

onde $J = 1.0$ é o acoplamento ferromagnético local (imitação entre vizinhos), $\alpha = 10.0$ é o termo antiferromagnético global (aversão a bolhas) e $M_t = \frac{1}{N}\sum_{i,j} S_{i,j}(t)$ é a magnetização instantânea.

* **Formação de Preços:** Formulação linearizada na variação de sentimento $\Delta M_{t+1} = M_{t+1} - M_t$ ($\kappa = 1.15$) com ruído térmico exógeno $\varepsilon_{t+1} \sim \mathcal{N}(0,1)$ ($\sigma_{\text{exo}} = 0.004$), gerando bolhas endógenas entre $162.2$ e $219.3$ unidades:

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

A rotação de carteiras dissipa em média **$62.6$ unidades** ($1000 \to 937.4$), fazendo relaxar a distribuição de riqueza para um perfil assimétrico **tipo Gamma com cauda exponencial**, mediana de **$749.0$** e **$66.8\%$** dos agentes em perda (moda inferior a $E_0$, Yakovenko & Rosser, 2009).

---

## 5. Estrutura do Repositório e Parâmetros de Simulação

### Ficheiros Principais

* `simulacao_mercado.py`: Motor numérico completo em Python (Monte Carlo GBM/fBM, dissipação de Landauer sintética e empírica, quebras de ergodicidade, espectro multiescala simbólico e modelo de Ising 2D de Bornholdt).
* `nvda_5d_estavel.csv`: Série temporal intradiária ao minuto da ação `NVDA` (5 dias úteis) utilizada na validação empírica.
* `Gráficos/`: Diretório de saída para todas as visualizações exportadas a $300\text{ dpi}$.
* `Artigo/`: Artigo científico em formato IEEE (`Termodinamica_do_DayTrading.tex`/`.pdf`, 4 páginas) e apresentação oral em Beamer (`Oral.tex`/`.pdf`, 13 slides).

### Parâmetros Calibrados e Simulados

| Parâmetro | Significado Físico / Descrição | Valor |
| :--- | :--- | :--- |
| $S_0$ | Cotação inicial de referência (`VWCE.DE`) | $171.32\text{ EUR}$ |
| $\mu$ | Coeficiente de advecção (*drift*) | $0.111338\text{ ano}^{-1}$ |
| $\sigma$ | Coeficiente de difusão / volatilidade | $0.137911\text{ ano}^{-1/2}$ |
| $a$ | Deriva efetiva típica ($\lvert \mu - \sigma^2/2 \rvert$) | $0.1018\text{ ano}^{-1}$ ($t^{\ast} \approx 1.8\text{ anos}$) |
| $H$ | Expoente de Hurst (linha de base normal e fBM) | $0.50$ ($0.25 \mid 0.50 \mid 0.75$) |
| $T, N_{\text{passos}}$ | Horizonte macroscópico e resolução diária | $1.0\text{ ano}$, $252\text{ sessões}$ |
| $N_{\text{simulações}}$ | Tamanho do *ensemble* de Monte Carlo | $5000\text{ trajetórias}$ |
| $dt_{\text{hf}}$ | Resolução intradiária ao minuto | $1 / (252 \times 390)\text{ anos}$ |
| $\gamma_L, N_{\text{emp}}$ | Fricção de Landauer e passos filtrados (`NVDA` e sint.) | $0.040\%$, $1845\text{ passos}$ ($\lvert r \rvert < 1.5\%$) |
| $L_{\text{CFD}}$ | Alavancagem intradiária CFD sobre ações (ESMA) | $5.0$ ($5:1$) |
| $K$ | Alfabeto simbólico quantílico ($\Delta t \in [1, 60]\text{ min}$) | $4\text{ estados}$ |
| $L_{\text{grid}}$ | Rede periódica de Ising 2D (Bornholdt) | $70 \times 70$ ($4900\text{ agentes}$) |
| $J, \alpha, \beta$ | Acoplamento local, aversão global e temp. inversa | $J = 1.0$, $\alpha = 10.0$, $\beta = 0.54$ ($\beta_c \approx 0.4407$) |
| $\kappa, \sigma_{\text{exo}}$ | Sensibilidade ao fluxo $\Delta M$ e ruído exógeno | $\kappa = 1.15$, $\sigma_{\text{exo}} = 0.004$ |
| $L_{\text{Ising}}, \gamma_0$ | Alavancagem e fricção basal no modelo de Ising | $L_{\text{Ising}} = 3.0$ ($3\times$), $\gamma_0 = 0.03\%$ |

---

## 6. Mapeamento das Visualizações Científicas

O script `simulacao_mercado.py` separa os cálculos analíticos (Secção 3 do código) da renderização gráfica (Secção 4), gerando 19 ficheiros PNG na pasta `Gráficos/` (incluindo as 9 figuras integradas no artigo científico e nos slides):

1. `01_trajetorias_mercado.png` *(Fig. 1 do artigo)*: Simulação de Monte Carlo do GBM ($500$ primeiras de $N = 5000$ trajetórias, $T = 1.0\text{ ano}$) calibrada no `VWCE.DE`.
2. `02_distribuicao_final.png`: Densidade empírica de preços em $T = 1$ vs. curva teórica Lognormal.
3. `03_distribuicao_retornos.png`: Histograma dos retornos logarítmicos diários vs. distribuição Gaussiana.
4. `04_drawdowns_maximos.png`: Distribuição comparativa dos *drawdowns* máximos nos três regimes de Hurst.
5. `05_probabilidade_lucro_tempo.png`: Evolução da probabilidade $P(S_T > S_0)$ até $20\text{ anos}$.
6. `06_sinal_vs_ruido.png` *(Fig. 2 do artigo)*: Comparação log-log entre sinal advectivo ($at$) e ruído difusivo ($\sigma\sqrt{t}$), evidenciando $t^{\ast} \approx 1.8\text{ anos}$.
7. `07_difusao_fracionaria.png`: Trajetória comparativa da mesma partícula sob os regimes $H \in \{0.25, 0.50, 0.75\}$.
8. `08_fuga_kramers.png`: Histograma dos tempos de primeira passagem face às barreiras absorventes ($+30\% / -20\%$).
9. `09_destino_particulas.png`: Distribuição percentual de escape superior, escape inferior e sobrevivência no poço.
10. `10_deslocamento_quadratico_medio.png`: Curvas de MSD em escala log-log e validação das leis de potência $t^{2H}$.
11. `11_autocorrelacao_microestados.png`: Coeficientes de autocorrelação *lag-1* dos incrementos nos três regimes.
12. `12_entropia_shannon.png`: Evolução temporal da entropia de Shannon no *ensemble*.
13. `13_termodinamica_day_trading.png` *(Fig. 3 do artigo)*: Distribuição final de capital ($5000$ agentes, $E_0 = 1000$, $L = 1$, $p = 0.50$) no GBM sintético calibrado na `NVDA` ($N_{\text{emp}} = 1845$, $\gamma_L = 0.040\%$, dissipação média de $522.2$).
14. `14_prova_empirica_NVDA.png` *(Fig. 4 do artigo)*: Dissipação empírica de Landauer na ação `NVDA` ao minuto ($N_{\text{emp}} = 1845$, $L = 1$, $\gamma_L = 0.040\%$, dissipação média de $522.7$).
15. `15a_ising_preco.png` *(Fig. 8 do artigo)*: Série temporal do preço sintético gerado por *spins* no modelo de Ising 2D de Bornholdt ($70 \times 70$, bolhas em $162.2\text{--}219.3$).
16. `15b_ising_capital.png` *(Fig. 9 do artigo)*: Distribuição final de capital no modelo de Ising 2D ($L_{\text{Ising}} = 3\times$, $\gamma_0 = 0.03\%$), convergindo para um perfil tipo Gamma com dissipação média de $62.6$, mediana $749.0$ e $66.8\%$ em perda.
17. `16a_demonio_derrota.png` *(Fig. 5 do artigo)*: Evolução do capital mediano na `NVDA` sob alavancagem CFD ($5:1$) para $p \in \{50\%, 60\%, 70\%, 75\%\}$, face ao limiar $p^{\ast} \approx 71.3\%$.
18. `16b_quebra_ergodicidade.png` *(Fig. 6 do artigo)*: Quebra de ergodicidade na `NVDA` para $p = 75\%$ (CFD $5:1$), confrontando média do *ensemble* ($\approx 1880$), mediana ($\approx 1830$) e banda $10\%\text{--}90\%$.
19. `17_espectro_multiescala_NVDA.png` *(Fig. 7 do artigo)*: Espectro multiescala da `NVDA` ($1\text{ a }60\text{ min}$), confrontando a taxa de entropia simbólica $h(\Delta t)/H_{\max}$ ($K = 4$) com o limiar crítico $p^{\ast}(\Delta t)$.

---

## 7. Referências Científicas

1. P. Fiedor, "Frequency effects on predictability of stock returns," in *Proc. IEEE Conf. Comput. Intell. Financial Eng. Econ. (CIFEr)*, London, U.K., Mar. 2014, pp. 247–254.
2. S. Bornholdt, "Expectation bubbles in a spin model of markets: Intermittency from frustration across scales," *Int. J. Mod. Phys. C*, vol. 12, no. 5, pp. 667–674, Aug. 2001 (arXiv:cond-mat/0105224v2, acedido out. 2026).
3. V. M. Yakovenko and J. B. Rosser, Jr., "Colloquium: Statistical mechanics of money, wealth, and income," *Rev. Mod. Phys.*, vol. 81, no. 4, pp. 1703–1725, Dec. 2009 (arXiv:0905.1518v2, acedido out. 2026).
4. J. M. R. Parrondo, J. M. Horowitz, and T. Sagawa, "Thermodynamics of information," *Nature Phys.*, vol. 11, no. 2, pp. 131–139, Feb. 2015.
5. P. Patrício, *Física Estatística Computacional* (Apontamentos da Unidade Curricular, não publicado). Lisboa: ISEL, 2026.
6. O. Peters and W. Klein, "Ergodicity breaking in geometric Brownian motion," *Phys. Rev. Lett.*, vol. 110, no. 10, Art. no. 100603, Mar. 2013.

---

## 8. Agradecimentos, Material de Apoio e Transparência

* **Dados e Código Aberto:** Séries históricas (`VWCE.DE` e `NVDA`) do **Yahoo! Finance**, recolhidas através da biblioteca de código aberto **`yfinance`** (Ran Aroussi, [github.com/ranaroussi/yfinance](https://github.com/ranaroussi/yfinance)).
* **Enquadramento Regulatório:** Documentação pública da **ESMA** (*European Securities and Markets Authority*) sobre medidas de intervenção e limites de alavancagem em CFDs ($5:1$ em ações individuais), consultada como material de apoio.
* **Uso de Inteligência Artificial:** Ferramentas de inteligência artificial auxiliaram no código computacional, na formatação LaTeX e na revisão semântica e lógica; toda a validação numérica, verificação bibliográfica e responsabilidade científica cabem integralmente ao autor.