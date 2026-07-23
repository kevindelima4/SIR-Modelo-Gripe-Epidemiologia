# -*- coding: utf-8 -*-
"""
sir_model.py

Modelo compartimental SIR (Suscetível-Infectado-Recuperado) para um cenário
hipotético de gripe sazonal, sem dinâmica vital, em população fechada.

Trabalho de graduação — Mathematical-Computational Modeling Applied to
Epidemiology (UFRPE).

Uso:
    pip install -r requirements.txt
    python sir_model.py

Saídas:
    - Métricas no console: cenário-base (R0=1,3), validação contra fórmulas
      teóricas do SIR, e análise de sensibilidade a R0 (0,9 / 1,3 / 2,1).
    - figures/curva_epidemica.png: S(t), I(t), R(t) do cenário-base.
"""

import os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt

# ============================= PARÂMETROS =============================
# Todos os parâmetros ficam centralizados aqui — sem "números mágicos"
# espalhados pelo restante do código.

N = 10_000              # População total, fechada e constante
I0 = 1                   # Casos-índice em t=0
R_INICIAL = 0            # Recuperados em t=0
S0 = N - I0 - R_INICIAL  # Suscetíveis em t=0

# R0 mediano da gripe sazonal ~1,3 (Biggerstaff et al., 2014, BMC Infect Dis)
R0_BASAL = 1.3
# Período infeccioso médio D=4 dias (Keeling & Rohani, 2008)
D_INFECCIOSO = 4.0
GAMMA = 1.0 / D_INFECCIOSO        # taxa de recuperação (1/dia)
BETA = R0_BASAL * GAMMA           # taxa de transmissão (1/dia)

T_FINAL = 160            # horizonte de simulação, em dias
N_PONTOS = 1600          # pontos de avaliação da solução

VALORES_R0_SENSIBILIDADE = [0.9, 1.3, 2.1]  # extremos + valor central da literatura
DIR_FIGURAS = "figures"


# ============================= MODELO =============================

def modelo_sir(t, y, beta, gamma, n_pop):
    """Sistema de EDOs do SIR. Retorna [dS/dt, dI/dt, dR/dt] no instante t."""
    s, i, r = y
    dS_dt = -beta * s * i / n_pop
    dI_dt = beta * s * i / n_pop - gamma * i
    dR_dt = gamma * i
    return [dS_dt, dI_dt, dR_dt]


def simular_sir(beta, gamma, n_pop, s0, i0, r0, t_final=T_FINAL):
    """Integra o sistema SIR pelo método RK45 (scipy.solve_ivp) e retorna a solução."""
    t_avaliacao = np.linspace(0, t_final, N_PONTOS)
    return solve_ivp(
        modelo_sir, (0, t_final), [s0, i0, r0],
        method="RK45", t_eval=t_avaliacao,
        args=(beta, gamma, n_pop), rtol=1e-8, atol=1e-8,
    )


def calcular_e_exibir_metricas(solucao, n_pop, beta, gamma, rotulo):
    """
    Calcula, imprime e retorna as métricas-chave da simulação: R0 efetivo,
    dia do pico de infectados, fração da população infectada no pico, e
    tamanho final da epidemia (attack rate = R(t_final)/N).

    Importante: se R0 <= 1 (abaixo do limiar epidêmico), I(t) decresce
    monotonicamente a partir do caso-índice — não existe um "pico" no
    sentido epidemiológico (o máximo trivial de I(t) ocorre em t=0). Nesse
    caso a função reporta explicitamente a ausência de epidemia, em vez de
    imprimir um "dia do pico" artificial e enganoso.
    """
    t = solucao.t
    s, i, r = solucao.y
    idx_pico = np.argmax(i)
    r0_efetivo = beta / gamma

    # Só houve epidemia de fato se I(t) chegou a crescer acima do caso-índice.
    houve_epidemia = i[idx_pico] > i[0]

    resultado = {
        "rotulo": rotulo,
        "R0_efetivo": r0_efetivo,
        "houve_epidemia": houve_epidemia,
        "dia_do_pico": t[idx_pico] if houve_epidemia else None,
        "fracao_infectada_pico": i[idx_pico] / n_pop,
        "attack_rate": r[-1] / n_pop,
    }

    print(f"\n--- {rotulo} ---")
    print(f"R0 efetivo                : {r0_efetivo:.3f}")
    if houve_epidemia:
        print(f"Dia do pico de infectados  : {resultado['dia_do_pico']:.1f} dias")
        print(f"Fração infectada no pico   : {resultado['fracao_infectada_pico']*100:.2f}%")
    else:
        print("Dia do pico de infectados  : não se aplica — R0 <= 1, sem epidemia "
              "(I(t) decresce monotonicamente a partir do caso-índice)")
        print(f"Fração infectada no pico   : {resultado['fracao_infectada_pico']*100:.2f}% "
              "(valor trivial em t=0)")
    print(f"Attack rate final          : {resultado['attack_rate']*100:.2f}%")
    return resultado


def plotar_curva_epidemica(solucao, caminho_saida):
    """Plota e salva S(t), I(t), R(t) sobrepostos (curva epidêmica clássica)."""
    t = solucao.t
    s, i, r = solucao.y

    plt.figure(figsize=(9, 6))
    plt.plot(t, s, label="Suscetíveis (S)", color="tab:blue", linewidth=2)
    plt.plot(t, i, label="Infectados (I)", color="tab:red", linewidth=2)
    plt.plot(t, r, label="Recuperados (R)", color="tab:green", linewidth=2)
    plt.xlabel("Tempo (dias)")
    plt.ylabel("Número de indivíduos")
    plt.title("Modelo SIR — Curva Epidêmica (Gripe Sazonal, N=10.000)")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(caminho_saida, dpi=150)
    plt.close()
    print(f"[OK] Gráfico salvo em: {caminho_saida}")


# ============================= FÓRMULAS TEÓRICAS (VALIDAÇÃO) =============================
# Resultados clássicos de Kermack & McKendrick (1927), usados para conferir
# a solução numérica (RK45) contra soluções fechadas do modelo SIR.

def pico_teorico(r0, s0, i0, n_pop):
    """
    Pico teórico de infectados, obtido do invariante do plano de fase do SIR
    (integrando dI/dS = -1 + N/(R0*S)):

        I(S) = I0 + S0 - S - (N/R0) * ln(S0/S)

    No pico, dI/dt=0 <=> S_pico = N/R0. Válido apenas se R0*S0/N > 1 (limiar
    epidêmico ultrapassado); caso contrário retorna (None, None), pois o
    "pico" cairia fora do domínio alcançável por S(t) (não há epidemia).
    """
    if r0 * s0 / n_pop <= 1:
        return None, None
    s_pico = n_pop / r0
    i_pico = i0 + s0 - s_pico - (n_pop / r0) * np.log(s0 / s_pico)
    return s_pico, i_pico


def tamanho_final_teorico(r0, s0, n_pop):
    """
    Attack rate teórico quando t->infinito, via a equação transcendental
    clássica do tamanho final de epidemia:

        x = (S0/N) * exp(-R0 * (1 - x)),   x = S(infinito)/N

    Resolvida numericamente por bisseção (scipy.optimize.brentq). Retorna
    1 - x, isto é, a fração final da população que foi infectada.
    """
    s0_frac = s0 / n_pop
    raiz = brentq(lambda x: x - s0_frac * np.exp(-r0 * (1 - x)), 1e-9, s0_frac)
    return 1 - raiz


def validar_contra_teoria(metricas_base):
    """
    Compara os resultados simulados (RK45) do cenário-base com as fórmulas
    teóricas fechadas do SIR, para demonstrar que a integração numérica está
    correta.
    """
    print("\n" + "=" * 60)
    print("VALIDAÇÃO: SIMULAÇÃO (RK45) vs. FÓRMULAS TEÓRICAS DO SIR")
    print("=" * 60)

    # --- Pico de infectados ---
    _, i_pico_teo = pico_teorico(R0_BASAL, S0, I0, N)
    i_pico_sim = metricas_base["fracao_infectada_pico"] * N
    erro_pico = abs(i_pico_sim - i_pico_teo) / i_pico_teo * 100
    print("\nPico de infectados (invariante do plano de fase):")
    print(f"  Teórico  : {i_pico_teo:.2f} pessoas")
    print(f"  Simulado : {i_pico_sim:.2f} pessoas")
    print(f"  Erro relativo: {erro_pico:.3f}%")

    # --- Tamanho final da epidemia (attack rate), t -> infinito ---
    z_teo = tamanho_final_teorico(R0_BASAL, S0, N)
    z_sim = metricas_base["attack_rate"]
    diferenca_pp = (z_teo - z_sim) * 100
    print(f"\nTamanho final da epidemia (equação transcendental, t->infinito):")
    print(f"  Teórico (t->infinito)      : {z_teo*100:.3f}%")
    print(f"  Simulado (t={T_FINAL} dias)      : {z_sim*100:.3f}%")
    print(f"  Diferença                   : {diferenca_pp:.2f} pontos percentuais")
    print(f"  (esperada: em t={T_FINAL} dias a epidemia ainda não terminou —")
    print(f"   ver I(t={T_FINAL}) abaixo — a fórmula teórica assume t->infinito)")

    # --- Checagem de convergência: rodar bem além de T_FINAL ---
    sol_longa = simular_sir(BETA, GAMMA, N, S0, I0, R_INICIAL, t_final=3000)
    i_final_curto = None
    sol_curta = simular_sir(BETA, GAMMA, N, S0, I0, R_INICIAL, t_final=T_FINAL)
    i_final_curto = sol_curta.y[1, -1]
    z_convergido = sol_longa.y[2, -1] / N
    print(f"\n  I(t={T_FINAL}) ainda não nulo: {i_final_curto:.1f} pessoas infectadas restantes")
    print(f"  Rodando a simulação até t=3000 dias, attack rate converge para "
          f"{z_convergido*100:.3f}% (erro vs. teoria: "
          f"{abs(z_convergido - z_teo)/z_teo*100:.4f}%)")


# ============================= ROTINA PRINCIPAL =============================

def main():
    os.makedirs(DIR_FIGURAS, exist_ok=True)

    print("=" * 60)
    print(f"MODELO SIR — GRIPE SAZONAL (N = {N:,})".replace(",", "."))
    print("=" * 60)
    print(f"gamma = {GAMMA:.4f}/dia | beta = {BETA:.4f}/dia | "
          f"R0 = {R0_BASAL} | horizonte = {T_FINAL} dias")

    # --- Cenário-base ---
    solucao_base = simular_sir(BETA, GAMMA, N, S0, I0, R_INICIAL)
    metricas_base = calcular_e_exibir_metricas(
        solucao_base, N, BETA, GAMMA, rotulo=f"Cenário-base (R0={R0_BASAL})"
    )
    plotar_curva_epidemica(
        solucao_base, os.path.join(DIR_FIGURAS, "curva_epidemica.png")
    )

    # --- Validação contra fórmulas teóricas fechadas do SIR ---
    validar_contra_teoria(metricas_base)

    # --- Análise de sensibilidade a R0 (métricas comparativas, sem gráfico) ---
    print("\n" + "=" * 60)
    print("ANÁLISE DE SENSIBILIDADE A R0")
    print("=" * 60)
    for r0_valor in VALORES_R0_SENSIBILIDADE:
        beta_r0 = r0_valor * GAMMA
        solucao_r0 = simular_sir(beta_r0, GAMMA, N, S0, I0, R_INICIAL)
        calcular_e_exibir_metricas(
            solucao_r0, N, beta_r0, GAMMA, rotulo=f"R0 = {r0_valor}"
        )

    print("\nConcluído. Ver figures/curva_epidemica.png")


if __name__ == "__main__":
    main()
