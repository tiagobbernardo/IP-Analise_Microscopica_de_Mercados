import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.stats import entropy

os.makedirs('Gráficos', exist_ok=True)

plt.rcParams.update({
    "axes.titlesize": 18,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
})

# Cores
base = "#17B0B0"
claro = "#97F2F2"
escuro = "#083F3F"
negro = "#031717"
branco = "#E8FCFC"

print("\nA INICIAR SIMULAÇÃO ...\n")

def iniciar_calculo(numero, descricao):
    """Regista o início de uma secção de cálculo."""
    print(f"[{numero}] A processar {descricao}...")

def concluir_calculo(numero):
    """Regista a conclusão de uma secção de cálculo."""
    print(f" -> [{numero}] Concluído.\n")

# ==========================================
# 1. PARÂMETROS GLOBAIS DO MERCADO (VWCE.DE - 5 ANOS)
# ==========================================
S0 = 171.32              # Preço inicial do ativo (EUR)
mu = 0.111338            # Tendência de crescimento (drift)
sigma = 0.137911         # Volatilidade (temperatura/agitação)
T = 1                    # Horizonte temporal
dias_uteis = 252         # Dias úteis do mercado financeiro
N_passos = int(dias_uteis * T) # Resolução
N_simulacoes = 5000      # Número de cenários a simular

dt = T / N_passos

# Regimes Termodinâmicos (Expoentes de Hurst)
H_sub = 0.25             # Subdifusão (Reversão à Média)
H_norm = 0.50            # Difusão Normal (Browniano Clássico)
H_sup = 0.75             # Superdifusão (Inércia/Manada)

# ==========================================
# 2. MOTOR DE MONTE CARLO (3 REGIMES - CHOLESKY)
# ==========================================
print(f"[1/14] A processar Motor de Monte Carlo (3 Regimes x {N_simulacoes} trajetórias)...")

rng = np.random.RandomState(42)
Z = rng.standard_normal((N_passos, N_simulacoes))
Z[0, :] = 0

def gerar_universos_fbm(H, S0, mu, sigma, T, N_passos, Z):
    t = np.linspace(0, T, N_passos)
    t_power = t**(2 * H)
    Cov = 0.5 * (
        t_power[:, np.newaxis]
        + t_power[np.newaxis, :]
        - np.abs(t[:, np.newaxis] - t[np.newaxis, :])**(2 * H)
    )
    Cov += np.eye(N_passos) * 1e-8  # Estabilidade numérica
    L = np.linalg.cholesky(Cov)

    W_H = np.dot(L, Z).T

    t_matrix = t.reshape(1, -1)
    precos = S0 * np.exp(mu * t_matrix - 0.5 * (sigma**2) * (t_matrix**(2 * H)) + sigma * W_H)
    return t, precos

tempos, precos_sub = gerar_universos_fbm(H_sub, S0, mu, sigma, T, N_passos, Z)
_, precos_norm = gerar_universos_fbm(H_norm, S0, mu, sigma, T, N_passos, Z)
_, precos_sup = gerar_universos_fbm(H_sup, S0, mu, sigma, T, N_passos, Z)

# O modelo normal abastece os Gráficos clássicos
precos = precos_norm
print(" -> Concluído.\n")

# ==========================================
# 3. CÁLCULOS E MÉTRICAS DA SIMULAÇÃO
# ==========================================

# 3.1. Estatísticas dos preços e distribuição final
iniciar_calculo("3.1", "estatísticas dos preços e distribuição final")
preco_medio = np.mean(precos, axis=0)
precos_finais = precos[:, -1]

x = np.linspace(np.min(precos_finais), np.max(precos_finais), 200)
mu_norm = np.log(S0) + (mu - 0.5 * sigma**2) * T
pdf_lognormal = (1 / (x * sigma * np.sqrt(T * 2 * np.pi))) * np.exp(
    -(np.log(x) - mu_norm)**2 / (2 * sigma**2 * T)
)
concluir_calculo("3.1")

# 3.2. Retornos logarítmicos e distribuição normal de referência
iniciar_calculo("3.2", "retornos logarítmicos e distribuição normal")
retornos_diarios = np.log(precos[:, 1:] / precos[:, :-1])
todos_retornos = retornos_diarios.ravel()
mu_ret = (mu - 0.5 * sigma**2) * dt
sigma_ret = sigma * np.sqrt(dt)
x_ret = np.linspace(np.min(todos_retornos), np.max(todos_retornos), 200)
pdf_normal = (1 / (sigma_ret * np.sqrt(2 * np.pi))) * np.exp(
    -(x_ret - mu_ret)**2 / (2 * sigma_ret**2)
)
concluir_calculo("3.2")

# 3.3. Risco: maximum drawdown em cada trajetória
iniciar_calculo("3.3", "maximum drawdown por trajetória")
def calcular_drawdowns(matriz):
    """Calcula a maior queda percentual face ao pico anterior de cada trajetória."""
    picos = np.maximum.accumulate(matriz, axis=1)
    dds = (matriz - picos) / picos
    return np.min(dds, axis=1) * 100

dd_sub = calcular_drawdowns(precos_sub)
dd_norm = calcular_drawdowns(precos_norm)
dd_sup = calcular_drawdowns(precos_sup)
media_dd_sub = np.mean(dd_sub)
media_dd_norm = np.mean(dd_norm)
media_dd_sup = np.mean(dd_sup)
concluir_calculo("3.3")

# 3.4. Probabilidade teórica de lucro ao longo de 20 anos
iniciar_calculo("3.4", "probabilidade teórica de lucro ao longo do tempo")
T_dias = np.arange(0, 20 * 252 + 1)
T_anos = T_dias / 252
drift_efetivo = mu - 0.5 * sigma**2
probabilidades_tempo = norm.cdf((drift_efetivo * np.sqrt(T_anos)) / sigma) * 100

milestones = {
    '1 Dia': 1, '1 Semana': 5, '1 Mês': 21,
    '1 Ano': 252, '10 Anos': 252 * 10, '20 Anos': 252 * 20
}
cores_milestones = [branco, claro, base, "#108888", "#054243", negro]
pontos_milestone = [
    (label, probabilidades_tempo[min(dias, len(T_anos) - 1)],
     T_anos[min(dias, len(T_anos) - 1)], cor)
    for (label, dias), cor in zip(milestones.items(), cores_milestones)
]
concluir_calculo("3.4")

# 3.5. Escalas de sinal e ruído e respetivos tempos críticos
iniciar_calculo("3.5", "escalas de sinal e ruído e tempos críticos")
minutos_por_ano = 252 * 6.5 * 60
t_minutos = np.logspace(0, np.log10(10 * minutos_por_ano), 500)
t_anos_array = t_minutos / minutos_por_ano
magnitude_drift = np.abs(drift_efetivo)
magnitude_sinal = magnitude_drift * t_anos_array
ruido_sub = sigma * (t_anos_array**H_sub)
ruido_norm = sigma * (t_anos_array**H_norm)
ruido_sup = sigma * (t_anos_array**H_sup)

desvios_x = [0.75, 1.15, 1.15]
alturas_y = [0.10, 0.10, 0.10]
tempos_criticos = [
    (cor, nome, dev_x, alt_y,
     (sigma / magnitude_drift)**(1 / (1 - H)))
    for H, cor, nome, dev_x, alt_y in zip(
        [H_sub, H_norm, H_sup], [claro, base, escuro], ["Sub", "Norm", "Sup"],
        desvios_x, alturas_y
    )
]
concluir_calculo("3.5")

# 3.6. Tempos de primeira passagem pelas barreiras de lucro e perda
iniciar_calculo("3.6", "tempos de primeira passagem pelas barreiras")
limite_sup = S0 * 1.30
limite_inf = S0 * 0.80

def analisar_primeiras_colisoes(matriz_precos, tempos_array):
    """Resume a primeira barreira atingida e a percentagem de trajetórias."""
    colisoes = (matriz_precos >= limite_sup) | (matriz_precos <= limite_inf)
    colidiu = np.any(colisoes, axis=1)
    indices_fuga = np.argmax(colisoes, axis=1)
    indices_colisoes = np.flatnonzero(colidiu)

    tempos_fuga = tempos_array[indices_fuga[colidiu]]
    precos_fuga = matriz_precos[indices_colisoes, indices_fuga[colidiu]]
    taxa_lucro = np.count_nonzero(precos_fuga >= limite_sup) / len(matriz_precos) * 100
    taxa_ruina = np.count_nonzero(precos_fuga <= limite_inf) / len(matriz_precos) * 100
    taxa_sobrevivencia = 100 - (np.sum(colidiu) / len(matriz_precos) * 100)

    return tempos_fuga, taxa_sobrevivencia, taxa_lucro, taxa_ruina

fuga_sub, surv_sub, l_sub, r_sub = analisar_primeiras_colisoes(precos_sub, tempos)
fuga_norm, surv_norm, l_norm, r_norm = analisar_primeiras_colisoes(precos_norm, tempos)
fuga_sup, surv_sup, l_sup, r_sup = analisar_primeiras_colisoes(precos_sup, tempos)
s_sub = 100 - (l_sub + r_sub)
s_norm = 100 - (l_norm + r_norm)
s_sup = 100 - (l_sup + r_sup)
medias_fuga = [
    np.mean(fuga) if len(fuga) > 0 else 0
    for fuga in (fuga_sub, fuga_norm, fuga_sup)
]

regimes = ['Subdifusão\n(Alta Fricção)', 'Difusão Normal\n(Padrão)', 'Superdifusão\n(Inércia)']
lucros = [l_sub, l_norm, l_sup]
ruinas = [r_sub, r_norm, r_sup]
sobrev = [s_sub, s_norm, s_sup]
largura = 0.55
concluir_calculo("3.6")

# 3.7. Componente estocástica e deslocamento quadrático médio (MSD)
iniciar_calculo("3.7", "componente estocástica e deslocamento quadrático médio")
X_sub = np.log(precos_sub / S0) - (mu - 0.5 * sigma**2) * tempos
X_norm = np.log(precos_norm / S0) - (mu - 0.5 * sigma**2) * tempos
X_sup = np.log(precos_sup / S0) - (mu - 0.5 * sigma**2) * tempos
msd_sub = np.var(X_sub, axis=0)
msd_norm = np.var(X_norm, axis=0)
msd_sup = np.var(X_sup, axis=0)
t_msd = tempos[1:]
concluir_calculo("3.7")

# 3.8. Autocorrelação de lag 1 dos retornos
iniciar_calculo("3.8", "autocorrelação de lag 1 dos retornos")
def calcular_autocorrelacao_lag1(matriz_precos):
    """Mede a correlação entre incrementos consecutivos em cada trajetória."""
    incrementos = np.log(matriz_precos[:, 1:] / matriz_precos[:, :-1])
    correlacoes = []
    for i in range(len(incrementos)):
        if np.std(incrementos[i, :-1]) > 0 and np.std(incrementos[i, 1:]) > 0:
            corr = np.corrcoef(incrementos[i, :-1], incrementos[i, 1:])[0, 1]
            correlacoes.append(corr)
    return np.mean(correlacoes)

corr_sub = calcular_autocorrelacao_lag1(precos_sub)
corr_norm = calcular_autocorrelacao_lag1(precos_norm)
corr_sup = calcular_autocorrelacao_lag1(precos_sup)
concluir_calculo("3.8")

# 3.9. Entropia de Shannon ao longo do tempo
iniciar_calculo("3.9", "entropia de Shannon ao longo do tempo")
def entropia_temporal(matriz_precos):
    """Estima a entropia da distribuição de preços a cada cinco passos."""
    entropias = []
    passos = range(1, matriz_precos.shape[1], 5)
    for t_idx in passos:
        counts, _ = np.histogram(matriz_precos[:, t_idx], bins=50, density=True)
        counts = counts[counts > 0]
        entropias.append(entropy(counts, base=2))
    return tempos[list(passos)], np.array(entropias)

t_ent, ent_sub = entropia_temporal(precos_sub)
_, ent_norm = entropia_temporal(precos_norm)
_, ent_sup = entropia_temporal(precos_sup)
concluir_calculo("3.9")

# 3.10. Prova Empírica com Dados Reais (NVIDIA - NVDA a 1 Minuto, 5 Dias Úteis)
iniciar_calculo("3.10", "prova empírica com dados reais (NVDA a 1 minuto - 5 dias úteis)")
minutos_dia = 390                # 6.5 horas de sessão regular por dia útil
dt_hf = 1 / (252 * minutos_dia)  # Passo temporal de 1 minuto expresso em anos
capital_inicial = 1000.0

# Preserva o estado exato do RNG à entrada da prova empírica para reprodutibilidade de 3.10, 3.12 e 3.13
_ = rng.standard_normal((5 * minutos_dia, N_simulacoes))
_ = rng.choice([-1, 1], size=(5 * minutos_dia - 1, N_simulacoes))

ficheiro_csv = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nvda_5d_estavel.csv")

if not os.path.exists(ficheiro_csv):
    raise FileNotFoundError(
        f"Ficheiro CSV da amostra NVDA não encontrado: {ficheiro_csv}"
    )

dados_nvda = pd.read_csv(ficheiro_csv)
if "Close" not in dados_nvda.columns:
    raise ValueError(f"O ficheiro CSV deve conter uma coluna 'Close': {ficheiro_csv}")

precos_reais = pd.to_numeric(dados_nvda["Close"], errors="coerce").dropna().to_numpy(dtype=float)
precos_reais = precos_reais[np.isfinite(precos_reais) & (precos_reais > 0)]
if len(precos_reais) < 2:
    raise ValueError("O CSV da NVDA deve conter pelo menos dois valores válidos de fecho.")

retornos_brutos_nvda = precos_reais[1:] / precos_reais[:-1] - 1
# Remover saltos noturnos entre sessões (|r| >= 1.5% num minuto) para isolar o day trading intradiário
retornos_reais = retornos_brutos_nvda[np.abs(retornos_brutos_nvda) < 0.015]
minutos_totais = len(retornos_reais)

# Fricção empírica realista em ações individuais (spread + slippage + taxa = 0.040%)
friccao_empirica = 0.0004
capital_agentes_real = np.full(N_simulacoes, capital_inicial)

acertos_real = rng.choice([-1, 1], size=(minutos_totais, N_simulacoes))
pnl_trades_real = acertos_real * np.abs(retornos_reais).reshape(-1, 1)

for t in range(minutos_totais):
    capital_agentes_real = capital_agentes_real * (1 + pnl_trades_real[t] - friccao_empirica)

capital_sobreviventes_real = capital_agentes_real[capital_agentes_real > 5]
media_final_real = np.mean(capital_agentes_real)
dissipacao_real = capital_inicial - media_final_real
concluir_calculo("3.10")

# 3.11. GBM Sintético Calibrado na NVDA (mesmo N_emp = 1845 e mesma fricção gamma_L = 0.040%)
iniciar_calculo("3.11", "GBM sintético calibrado nos parâmetros intradiários da NVDA")
log_ret_nvda = np.log1p(retornos_reais)
mu_log_nvda_1m = np.mean(log_ret_nvda)       # (mu - 0.5*sigma^2)*dt_hf empírico
sigma_nvda_1m = np.std(log_ret_nvda, ddof=1) # sigma*sqrt(dt_hf) empírico
mu_nvda_anual = (mu_log_nvda_1m + 0.5 * sigma_nvda_1m**2) / dt_hf
sigma_nvda_anual = sigma_nvda_1m / np.sqrt(dt_hf)

# Gerador independente para não alterar a sequência estocástica de 3.12 (Ising) e 3.13 (Demónio)
rng_sint_nvda = np.random.RandomState(42)
Z_nvda_sint = rng_sint_nvda.standard_normal((minutos_totais, N_simulacoes))
retornos_hf_nvda_sint = np.exp(mu_log_nvda_1m + sigma_nvda_1m * Z_nvda_sint) - 1.0

capital_agentes_sint_nvda = np.full(N_simulacoes, capital_inicial)
acertos_sint_nvda = rng_sint_nvda.choice([-1, 1], size=(minutos_totais, N_simulacoes))
pnl_trades_sint_nvda = acertos_sint_nvda * np.abs(retornos_hf_nvda_sint)

for t in range(minutos_totais):
    capital_agentes_sint_nvda = capital_agentes_sint_nvda * (1.0 + pnl_trades_sint_nvda[t] - friccao_empirica)

capital_sobreviventes = capital_agentes_sint_nvda[capital_agentes_sint_nvda > 5]
media_capital_final = np.mean(capital_agentes_sint_nvda)
dissipacao_total = capital_inicial - media_capital_final
concluir_calculo("3.11")

# 3.12. Modelação de Agentes via Modelo de Ising 2D Assíncrono (Bornholdt, 2001)
iniciar_calculo("3.12", "modelo de Ising 2D assíncrono (bolhas, crashes e Landauer)")
L_grid = 70
N_ising = L_grid * L_grid         # 4900 agentes numa rede 2D com fronteiras periódicas
passos_ising = 1000

J_ising = 1.0                     # Acoplamento ferromagnético local (imitação entre vizinhos)
alpha_ising = 10.0                # Força contrariadora global (medo de bolha / reversão)
beta_T = 0.54                     # Inverso da temperatura (regime subcrítico: beta > beta_c ~ 0.4407)
taxa_atualizacao = 0.30           # Atualização assíncrona parcial (30% dos agentes por passo)
alavancagem_ising = 3.0           # Exposição do capital por posição
friccao_base_ising = 0.0003       # Custo base de Landauer por mudança de posição (flip)
gamma_liquidez = 3.0              # Alargamento do spread em momentos de pânico (|M| alto)
kappa_fluxo = 1.15                # Sensibilidade do preço ao fluxo líquido de ordens (Delta M)
ruido_exogeno = 0.004             # Ruído térmico externo de alta frequência

S_grid = rng.choice([-1, 1], size=(L_grid, L_grid))
magnetizacao = np.zeros(passos_ising)
precos_ising = np.zeros(passos_ising)
precos_ising[0] = S0

capital_ising = np.full(N_ising, capital_inicial)
M_anterior = np.mean(S_grid)

for t in range(1, passos_ising):
    M_atual = np.mean(S_grid)
    magnetizacao[t] = M_atual

    # Soma dos 4 vizinhos mais próximos na rede 2D (interação local de Ising)
    vizinhos = (
        np.roll(S_grid, 1, axis=0) + np.roll(S_grid, -1, axis=0) +
        np.roll(S_grid, 1, axis=1) + np.roll(S_grid, -1, axis=1)
    )

    # Campo local de Bornholdt (2001): imitação local - reversão global
    h_local = J_ising * vizinhos - alpha_ising * S_grid * np.abs(M_atual)
    prob_up = 1 / (1 + np.exp(-2 * beta_T * h_local))

    mascara_ativos = rng.uniform(size=(L_grid, L_grid)) < taxa_atualizacao
    proposta_spins = np.where(rng.uniform(size=(L_grid, L_grid)) < prob_up, 1, -1)
    S_grid_novo = np.where(mascara_ativos, proposta_spins, S_grid)

    M_novo = np.mean(S_grid_novo)
    delta_M = M_novo - M_anterior

    # Retorno movido exclusivamente pelo fluxo líquido de ordens (Delta M) e ruído térmico
    retorno_t = kappa_fluxo * delta_M + ruido_exogeno * rng.standard_normal()
    precos_ising[t] = precos_ising[t-1] * np.exp(retorno_t)

    # Fricção dinâmica de Landauer aplicada apenas a quem altera o spin
    S_flat = S_grid.ravel()
    S_novo_flat = S_grid_novo.ravel()
    friccao_dinamica = friccao_base_ising * (1 + gamma_liquidez * np.abs(M_atual))
    flips = np.abs(S_novo_flat - S_flat) / 2

    # Câmara de compensação de soma nula ponderada pelo capital (Yakovenko & Rosser, 2009)
    retornos_brutos = alavancagem_ising * S_flat * retorno_t
    capital_total = np.sum(capital_ising)
    if capital_total > 0:
        retorno_medio_ponderado = np.sum(capital_ising * retornos_brutos) / capital_total
    else:
        retorno_medio_ponderado = 0.0

    pnl_liquido = (retornos_brutos - retorno_medio_ponderado) - flips * friccao_dinamica * alavancagem_ising
    capital_ising = np.maximum(capital_ising * (1 + pnl_liquido), 0.0)

    S_grid = S_grid_novo
    M_anterior = M_novo

capital_sobreviventes_ising = capital_ising[capital_ising > 10]
media_ising_final = np.mean(capital_ising)
dissipacao_ising = capital_inicial - media_ising_final
concluir_calculo("3.12")

# 3.13. O Demónio de Maxwell Clarividente & Quebra de Ergodicidade
iniciar_calculo("3.13", "demónio de Maxwell com vantagem informacional e ergodicidade")
niveis_clarividencia = [0.50, 0.60, 0.70, 0.75]
alavancagem_cfd = 5.0  # Alavancagem regulada típica para CFDs sobre ações individuais (5:1)
trajetorias_media_demonio = {}
trajetorias_mediana_demonio = {}
trajetorias_p10_demonio = {}
trajetorias_p90_demonio = {}

sinais_reais = np.sign(retornos_reais).reshape(-1, 1)
magnitudes_reais = np.abs(retornos_reais).reshape(-1, 1)

for p_acerto in niveis_clarividencia:
    cap_temp = np.full((minutos_totais + 1, N_simulacoes), capital_inicial)
    direcao_prevista = np.where(
        rng.uniform(size=(minutos_totais, N_simulacoes)) < p_acerto,
        sinais_reais,
        -sinais_reais
    )
    pnl_passo = alavancagem_cfd * ((direcao_prevista * sinais_reais) * magnitudes_reais - friccao_empirica)

    fatores_crescimento = np.maximum(1.0 + pnl_passo, 1e-6)
    cap_temp[1:] = capital_inicial * np.cumprod(fatores_crescimento, axis=0)

    trajetorias_media_demonio[p_acerto] = np.mean(cap_temp, axis=1)
    trajetorias_mediana_demonio[p_acerto] = np.median(cap_temp, axis=1)
    trajetorias_p10_demonio[p_acerto] = np.percentile(cap_temp, 10, axis=1)
    trajetorias_p90_demonio[p_acerto] = np.percentile(cap_temp, 90, axis=1)

amplitude_media_1m = np.mean(magnitudes_reais)
p_critico_teorico = 0.5 + (friccao_empirica / (2 * amplitude_media_1m))
concluir_calculo("3.13")

# 3.14. Espectro Multiescala Empírico no NVIDIA (Fiedor, 2014)
iniciar_calculo("3.14", "entropia multiescala simbólica e limiar p* no NVDA")
retornos_intraday_1m = retornos_reais
precos_intraday = S0 * np.exp(np.insert(np.cumsum(retornos_intraday_1m), 0, 0.0))

escalas_minutos = [1, 2, 3, 5, 10, 15, 30, 60]
taxa_entropia_condicional = []
p_critico_escalas = []
K_estados = 4  # Alfabeto simbólico de 4 quartis (Fiedor, 2014)

for k in escalas_minutos:
    precos_escala = precos_intraday[::k]
    ret_escala = np.diff(np.log(precos_escala))

    # 1. Limiar crítico p*(Delta t) exigido para vencer o spread nessa escala
    p_crit_k = 0.5 + (friccao_empirica / (2 * np.mean(np.abs(ret_escala))))
    p_critico_escalas.append(p_crit_k * 100)

    # 2. Discretização simbólica em K quartis equiprováveis
    quartis = np.quantile(ret_escala, np.linspace(0, 1, K_estados + 1))
    simbolos = np.digitize(ret_escala, quartis[1:-1])

    # Entropia marginal H(X_t) e conjunta H(X_t, X_{t-1}) -> h = H(X_t | X_{t-1})
    _, cont_marg = np.unique(simbolos, return_counts=True)
    H_marg = entropy(cont_marg, base=2)

    pares = simbolos[:-1] * K_estados + simbolos[1:]
    _, cont_conj = np.unique(pares, return_counts=True)
    H_conj = entropy(cont_conj, base=2)

    h_normalizada = (H_conj - H_marg) / np.log2(K_estados)
    taxa_entropia_condicional.append(h_normalizada)

taxa_entropia_condicional = np.array(taxa_entropia_condicional)
p_critico_escalas = np.array(p_critico_escalas)
concluir_calculo("3.14")

# ==========================================
# 4. GERAÇÃO DOS GRÁFICOS
# ==========================================

def gerar_grafico_01():
    print("[2/14] A gerar Gráfico 1 (Cenários de Mercado)...")
    plt.figure(figsize=(10, 6))
    plt.plot(tempos, precos[:min(500, N_simulacoes), :].T, lw=1, alpha=0.08, color=base)
    plt.xlim(0, T)
    plt.plot(tempos, preco_medio, lw=2.5, color=escuro, label='Trajetória Média Esperada')
    plt.title('Simulação de Monte Carlo: Movimento Browniano Geométrico')
    plt.xlabel('Tempo (Anos)')
    plt.ylabel('Preço do Ativo')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.savefig('Gráficos/01_trajetorias_mercado.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(" -> Exportado como '01_trajetorias_mercado.png'.\n")

def gerar_grafico_06():
    print("[7/14] A gerar Gráfico 6 (Colapso Termodinâmico: Sinal vs Ruído)...")
    plt.figure(figsize=(10, 6))
    plt.plot(t_anos_array, magnitude_sinal, color=negro, lw=2.5, label=r'Sinal Advectivo Efetivo ($a\,t$)')
    plt.plot(t_anos_array, ruido_norm, color=base, lw=2.5, linestyle='--', label=r'Ruído Difusivo ($\sigma \sqrt{t}$)')
    plt.xscale('log')
    plt.yscale('log')
    plt.xlim(left=t_anos_array[0] * 0.5, right=t_anos_array[-1] * 1.5)
    t_critico = (sigma / magnitude_drift)**2
    mag_critica = magnitude_drift * t_critico
    plt.scatter(t_critico, mag_critica, color=escuro, s=45, edgecolor=negro, zorder=5)
    plt.axvline(t_critico, color=escuro, linestyle=':', lw=1.8)
    plt.text(t_critico * 1.18, mag_critica * 0.12, f'$t^* \\approx {t_critico:.1f}$ Anos',
             color=escuro, weight='bold', rotation=90, va='top', fontsize=11)
    plt.title('Colapso Termodinâmico do Day Trading: Sinal vs. Ruído')
    plt.xlabel('Horizonte Temporal (Escala Logarítmica de Anos)')
    plt.ylabel('Magnitude da Força no Preço')
    plt.legend(loc='upper left')
    plt.grid(alpha=0.25, which='both')
    plt.savefig('Gráficos/06_sinal_vs_ruido.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(" -> Exportado como '06_sinal_vs_ruido.png'.\n")

# Gráfico 13: GBM Sintético Calibrado na NVDA (mesmo N_emp e fricção gamma_L = 0.040%)
def gerar_grafico_13():
    print("[14/14] A gerar Gráfico 13 (GBM Sintético Calibrado na NVDA)...")
    plt.figure(figsize=(10, 6))
    plt.hist(capital_sobreviventes, bins=60, density=True, alpha=0.7, color=base, edgecolor=escuro)
    plt.axvline(capital_inicial, color=negro, linestyle='--', lw=2, label=r'Capital Inicial (Energia $E_0$)')
    plt.axvline(media_capital_final, color=claro, lw=2.5,
                label=f'Média Final (Dissipação: {dissipacao_total:.1f})')
    plt.title('Modelo Sintético (GBM Calibrado na NVDA): Dissipação de Landauer')
    plt.xlabel('Capital Acumulado dos Agentes (Energia do Ensamble)')
    plt.ylabel('Densidade de Agentes')
    plt.legend(loc='upper right')
    plt.grid(alpha=0.3)
    plt.savefig('Gráficos/13_termodinamica_day_trading.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(" -> Exportado como '13_termodinamica_day_trading.png'.\n")

# Gráfico 14: Prova Empírica com Dados Reais (NVIDIA)
def gerar_grafico_14():
    print("[15/15] A gerar Gráfico 14 (Prova Empírica NVIDIA)...")
    plt.figure(figsize=(10, 6))
    plt.hist(capital_sobreviventes_real, bins=60, density=True, alpha=0.7, color=base, edgecolor=escuro)
    plt.axvline(capital_inicial, color=negro, linestyle='--', lw=2, label=r'Capital Inicial (Energia $E_0$)')
    plt.axvline(media_final_real, color=claro, lw=2.5,
                label=f'Média Final (Dissipação: {dissipacao_real:.1f})')
    plt.title('Prova Empírica (NVIDIA): Termodinâmica do Day Trading a 1 Minuto')
    plt.xlabel('Capital Acumulado dos Agentes (Energia do Ensamble)')
    plt.ylabel('Densidade de Agentes')
    plt.legend(loc='upper right')
    plt.grid(alpha=0.3)
    plt.savefig('Gráficos/14_prova_empirica_NVDA.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(" -> Exportado como '14_prova_empirica_NVDA.png'.\n")

# Gráfico 15 (Separado em 15a e 15b para coluna única IEEE)
def gerar_grafico_15():
    print("[16/18] A gerar Gráficos 15a e 15b (Modelo de Ising e Bolhas Especulativas)...")

    # 15a: Preço Gerado por Spins (Efeito Manada e Bolhas)
    plt.figure(figsize=(10, 6))
    plt.plot(range(passos_ising), precos_ising, color=escuro, lw=2)
    plt.title('Mecânica Estatística: Preço Gerado por Spins')
    plt.xlabel('Tempo Estocástico (Passos de Simulação)')
    plt.ylabel(r'Preço Sintético ($P_t$)')
    plt.grid(alpha=0.3)
    plt.savefig('Gráficos/15a_ising_preco.png', dpi=300, bbox_inches='tight')
    plt.close()

    # 15b: Distribuição de Capital e Princípio de Landauer
    plt.figure(figsize=(10, 6))
    plt.hist(capital_sobreviventes_ising, bins=50, range=(0, 6500),
             density=True, alpha=0.7, color=base, edgecolor=negro)
    plt.xlim(0, 6500)
    plt.axvline(capital_inicial, color=negro, linestyle='--', lw=2, label=r'Capital Inicial ($E_0$)')
    plt.axvline(media_ising_final, color=claro, lw=2.5,
                label=f'Média Final (Dissipação: {dissipacao_ising:.1f})')
    plt.title('Distribuição de Capital (Termodinâmica de Portefólio)')
    plt.xlabel('Capital Acumulado dos Agentes')
    plt.ylabel('Densidade')
    plt.legend(loc='upper right')
    plt.grid(alpha=0.3)
    plt.savefig('Gráficos/15b_ising_capital.png', dpi=300, bbox_inches='tight')
    plt.close()

    print(" -> Exportados como '15a_ising_preco.png' e '15b_ising_capital.png'.\n")

# Gráfico 16 (Separado em 16a e 16b com escala logarítmica para NVDA)
def gerar_grafico_16():
    print("[17/18] A gerar Gráficos 16a e 16b (Demónio Clarividente e Ergodicidade - NVDA)...")
    tempo_min = np.arange(minutos_totais + 1)
    cores_p = [claro, base, escuro, negro]

    # 16a: Evolução da Mediana sob Alavancagem (CFD 5:1)
    plt.figure(figsize=(10, 6))
    for p_acerto, cor in zip(niveis_clarividencia, cores_p):
        label_txt = rf'Acerto $p = {p_acerto*100:.0f}\%$'
        if p_acerto == 0.50:
            label_txt += ' (Ruído)'
        plt.plot(tempo_min, trajetorias_mediana_demonio[p_acerto], color=cor, lw=2.5, label=label_txt)

    plt.axhline(capital_inicial, color=negro, linestyle=':', alpha=0.7, label=r'Capital Inicial ($E_0$)')
    plt.yscale('log')
    plt.title(rf'Derrota do Demónio NVDA (Limiar $p^* = {p_critico_teorico*100:.1f}\%$, CFD 5x)')
    plt.xlabel('Tempo de Negociação (Minutos Intradiários NVDA)')
    plt.ylabel('Capital Mediano (Escala Log)')
    plt.legend(loc='lower left')
    plt.grid(alpha=0.3, which='both')
    plt.savefig('Gráficos/16a_demonio_derrota.png', dpi=300, bbox_inches='tight')
    plt.close()

    # 16b: Quebra de Ergodicidade para um Demónio acima do Limiar (p = 75%)
    p_destaque = 0.75
    plt.figure(figsize=(10, 6))
    plt.plot(tempo_min, trajetorias_media_demonio[p_destaque], color=escuro, lw=2.5,
             label=rf'Média do Ensamble ($p={p_destaque*100:.0f}\%$)')
    plt.plot(tempo_min, trajetorias_mediana_demonio[p_destaque], color=base, lw=2.5, linestyle='--',
             label=rf'Mediana / Típica ($p={p_destaque*100:.0f}\%$)')
    plt.fill_between(tempo_min, trajetorias_p10_demonio[p_destaque],
                     trajetorias_p90_demonio[p_destaque], color=claro, alpha=0.25,
                     label='Dispersão (10%–90%)')
    plt.axhline(capital_inicial, color=negro, linestyle=':', alpha=0.7)
    plt.yscale('log')
    plt.title('Quebra de Ergodicidade NVDA: Média vs. Destino Típico (CFD 5x)')
    plt.xlabel('Tempo de Negociação (Minutos Intradiários NVDA)')
    plt.ylabel('Capital Acumulado (Escala Log)')
    plt.legend(loc='upper left')
    plt.grid(alpha=0.3, which='both')
    plt.savefig('Gráficos/16b_quebra_ergodicidade.png', dpi=300, bbox_inches='tight')
    plt.close()

    print(" -> Exportados como '16a_demonio_derrota.png' e '16b_quebra_ergodicidade.png'.\n")

# Gráfico 17: Espectro Multiescala Empírico no NVIDIA (Fiedor, 2014)
def gerar_grafico_17():
    print("[18/18] A gerar Gráfico 17 (Entropia Multiescala e Limiar Crítico p*)...")
    fig, ax1 = plt.subplots(figsize=(10, 6))

    linha1 = ax1.plot(escalas_minutos, p_critico_escalas, color=escuro, marker='o', lw=2.5,
                      label=r'Precisão Crítica Exigida $p^*(\Delta t)$ (%)')
    ax1.axhline(50.0, color=negro, linestyle='--', lw=1.5, label=r'Limite de Mercado Eficiente ($p = 50\%$)')
    ax1.set_xscale('log')
    ax1.set_xlabel(r'Escala Temporal $\Delta t$ (Minutos Intradiários - Escala Log)')
    ax1.set_ylabel(r'Taxa de Acerto Mínima $p^*(\Delta t)$ (%)', color=escuro)
    ax1.tick_params(axis='y', labelcolor=escuro)
    ax1.grid(alpha=0.3, which='both')

    ax2 = ax1.twinx()
    linha2 = ax2.plot(escalas_minutos, taxa_entropia_condicional, color=base, marker='s', lw=2.5, linestyle='-.',
                      label=r'Taxa de Entropia Simbólica $h(\Delta t) / H_{\max}$')
    ax2.set_ylabel(r'Taxa de Entropia Normalizada ($h / H_{\max}$)', color=base)
    ax2.tick_params(axis='y', labelcolor=base)
    ax2.set_ylim(0.80, 1.02)

    linhas = linha1 + linha2
    labels = [l.get_label() for l in linhas]
    ax1.legend(linhas, labels, loc='center right')

    plt.title(r'Colapso Microscópico Empírico (NVDA): Entropia e Limiar $p^*$ vs. $\Delta t$')
    plt.tight_layout()
    plt.savefig('Gráficos/17_espectro_multiescala_NVDA.png', dpi=300, bbox_inches='tight')
    plt.close()
    print(" -> Exportado como '17_espectro_multiescala_NVDA.png'.\n")

def gerar_graficos():
    gerar_grafico_13()
    gerar_grafico_14()
    gerar_grafico_15()
    gerar_grafico_16()
    gerar_grafico_17()

gerar_graficos()

print("Simulação Concluída")