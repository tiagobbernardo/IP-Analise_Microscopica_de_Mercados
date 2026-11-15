import numpy as np
import yfinance as yf


def calcular_termodinamica_mercado(ticker="E500.DE", periodo="5y"):
    """Extrai preços do Yahoo Finance e devolve drift e volatilidade anualizados."""
    dados = yf.download(ticker, period=periodo, progress=False)
    if dados.empty or 'Close' not in dados:
        raise ValueError(f"Não foi possível obter dados para o ticker '{ticker}'.")

    precos_fecho = dados['Close'].dropna().to_numpy()
    if len(precos_fecho) < 2:
        raise ValueError(f"Não há dados suficientes para o ticker '{ticker}'.")

    retornos = np.log(precos_fecho[1:] / precos_fecho[:-1])
    sigma_diario = np.std(retornos)
    mu_diario = np.mean(retornos)

    sigma_anual = sigma_diario * np.sqrt(252)
    mu_anual = (mu_diario + 0.5 * sigma_diario**2) * 252
    return ticker, mu_anual, sigma_anual


def main():
    ticker, mu_anual, sigma_anual = calcular_termodinamica_mercado()
    print(f"Ativo: {ticker}")
    print(f"Advecção / Drift (\u03bc): {mu_anual:.6f} ({mu_anual*100:.2f}% ao ano)")
    print(f"Volatilidade (\u03c3): {sigma_anual:.6f} ({sigma_anual*100:.2f}% ao ano)")


if __name__ == "__main__":
    main()