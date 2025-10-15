# -*- coding: utf-8 -*-
"""
Relatório de Projeto – Controle Digital (N2)
Simulação e Comparação de Controladores Dead-beat e Dahlin para um Servomotor.

Este script implementa e compara dois controladores digitais aplicados a um
modelo de servomotor. A análise inclui a resposta ao degrau no caso nominal
e um teste de robustez a variações nos parâmetros da planta.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

# =============================================================================
# 1. PARÂMETROS DA PLANTA E DA SIMULAÇÃO
# =============================================================================

# Parâmetros da planta contínua G(s) = K / (s * (tau*s + 1))
# Para G(s) = 2 / (s^2 + 2s) = 2 / (s*(s+2)), temos:
# 1/tau = 2  => tau = 0.5
# K/tau = 2  => K = 1.0
K_planta = 1.0
tau_planta = 0.5

# Período de amostragem (Ts) em segundos
Ts = 0.05

# Parâmetros da simulação
N = 250  # Número de amostras para simular (equivalente a 12.5s)
t = np.arange(N) * Ts  # Vetor de tempo em segundos

# Referência: degrau unitário
r = np.ones(N)

# Saturação do atuador (sinal de controle u[k])
usar_saturacao = True
u_min, u_max = -12.0, 12.0

# Parâmetro do controlador de Dahlin (constante de tempo desejada)
# Um tau_c maior torna a resposta mais lenta e suave (mais robusta)
tau_c = 0.25

print("="*50)
print("Iniciando Simulação de Controle Digital")
print(f"Período de Amostragem (Ts): {Ts*1000} ms")
print(f"Constante de Tempo de Dahlin (τc): {tau_c} s")
print("="*50)

# =============================================================================
# 2. MODELO DA PLANTA E DISCRETIZAÇÃO (ZOH)
# =============================================================================

# Função de transferência contínua do servomotor (modelo para o controlador)
# G(s) = (K/tau) / (s^2 + (1/tau)*s)
num_cont = [K_planta / tau_planta]
den_cont = [1.0, 1 / tau_planta, 0.0]

# Discretização usando Zero-Order Hold (ZOH)
num_d, den_d, _ = signal.cont2discrete((num_cont, den_cont), Ts, method='zoh')

# Extrai e normaliza os coeficientes da função de transferência discreta G(z)
b = np.squeeze(num_d)
a = np.squeeze(den_d)
if abs(a[0] - 1.0) > 1e-9:
    b /= a[0]
    a /= a[0]

# Determina o atraso de transporte (j0)
try:
    j0 = np.where(np.abs(b) > 1e-9)[0][0]
    b_lead = b[j0]
except IndexError:
    raise RuntimeError("Numerador discreto é zero. Verifique a discretização.")

print("\nPlanta Discretizada (Modelo do Controlador):")
print(f"a = {np.round(a, 4)}")
print(f"b = {np.round(b, 4)}")
print(f"Atraso intrínseco (j0): {j0} amostras")
print(f"Coeficiente principal (b_lead): {b_lead:.4f}\n")

# =============================================================================
# 3. FUNÇÕES AUXILIARES PARA SIMULAÇÃO
# =============================================================================

def simular_passo_planta(y_hist, u_hist, k, a_p, b_p):
    """
    Calcula a saída da planta y[k] com base nos valores passados de y e u.
    y[k] = -a1*y[k-1] - a2*y[k-2] + b0*u[k] + b1*u[k-1] + ...
    """
    y_new = 0.0
    for i in range(1, len(a_p)):
        if k - i >= 0:
            y_new -= a_p[i] * y_hist[k - i]
    for j in range(len(b_p)):
        if k - j >= 0:
            y_new += b_p[j] * u_hist[k - j]
    return y_new

def calcular_sinal_controle(y_alvo, y_hist, u_hist, k, a_m, b_m, j0_m, b_lead_m):
    """
    Calcula u[k-j0] para que y[k] atinja y_alvo (inversão do modelo).
    u[k-j0] = (y_alvo - Σ(-ai*y[k-i]) - Σ(bj*u[k-j])) / b_j0
    """
    rhs = y_alvo
    for i in range(1, len(a_m)):
        if k - i >= 0:
            rhs += a_m[i] * y_hist[k - i]
    for j in range(len(b_m)):
        if j != j0_m:
            if k - j >= 0:
                rhs -= b_m[j] * u_hist[k - j]
    return rhs / b_lead_m

# =============================================================================
# 4. SIMULAÇÃO - CASO NOMINAL
# =============================================================================

# --- Controlador Dead-beat ---
y_db, u_db = np.zeros(N), np.zeros(N + j0)
for k in range(N):
    u_val = calcular_sinal_controle(r[k], y_db, u_db, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_db[k - j0] = u_val
    y_db[k] = simular_passo_planta(y_db, u_db, k, a, b)

# --- Controlador Dahlin ---
alpha = np.exp(-Ts / tau_c)
y_m = np.zeros(N)
y_dh, u_dh = np.zeros(N), np.zeros(N + j0)
for k in range(N):
    y_m[k] = alpha * (y_m[k - 1] if k > 0 else 0) + (1 - alpha) * r[k]
    u_val = calcular_sinal_controle(y_m[k], y_dh, u_dh, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_dh[k - j0] = u_val
    y_dh[k] = simular_passo_planta(y_dh, u_dh, k, a, b)

# =============================================================================
# 5. ANÁLISE DE ROBUSTEZ (PLANTA REAL != MODELO)
# =============================================================================

K_real = K_planta * 1.25
num_cont_real = [K_real / tau_planta]
den_cont_real = [1.0, 1 / tau_planta, 0.0]
num_d_real, den_d_real, _ = signal.cont2discrete((num_cont_real, den_cont_real), Ts, method='zoh')
b_real = np.squeeze(num_d_real)
a_real = np.squeeze(den_d_real)

print("\nAnálise de Robustez:")
print(f"Ganho do modelo K_planta = {K_planta:.2f}")
print(f"Ganho da planta real K_real = {K_real:.2f}\n")

# --- Dead-beat com erro de modelo ---
y_db_r, u_db_r = np.zeros(N), np.zeros(N + j0)
for k in range(N):
    u_val = calcular_sinal_controle(r[k], y_db_r, u_db_r, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_db_r[k - j0] = u_val
    y_db_r[k] = simular_passo_planta(y_db_r, u_db_r, k, a_real, b_real)

# --- Dahlin com erro de modelo ---
y_dh_r, u_dh_r = np.zeros(N), np.zeros(N + j0)
for k in range(N):
    y_m_r = alpha * (y_dh_r[k - 1] if k > 0 else 0) + (1 - alpha) * r[k] # Modelo de ref usa y_dh_r
    u_val = calcular_sinal_controle(y_m_r, y_dh_r, u_dh_r, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_dh_r[k - j0] = u_val
    y_dh_r[k] = simular_passo_planta(y_dh_r, u_dh_r, k, a_real, b_real)

# =============================================================================
# 6. CÁLCULO DE MÉTRICAS E VISUALIZAÇÃO
# =============================================================================

def calcular_metricas(y, u, r_in):
    erro = r_in - y
    IAE = np.sum(np.abs(erro)) * Ts
    ISE = np.sum(erro**2) * Ts
    max_u = np.max(np.abs(u)) if len(u) > 0 else 0
    overshoot = (np.max(y) / r_in[-1] - 1) * 100 if np.max(y) > r_in[-1] else 0
    return {"IAE": IAE, "ISE": ISE, "Max|u|": max_u, "Overshoot (%)": overshoot}

def imprimir_metricas_formatadas(nome_controlador, metricas):
    print(f"{nome_controlador}:")
    print(f"  IAE           = {metricas['IAE']:.4f}")
    print(f"  ISE           = {metricas['ISE']:.4f}")
    print(f"  Max|u|         = {metricas['Max|u|']:.2f}")
    print(f"  Overshoot (%) = {metricas['Overshoot (%)']:.2f}")

# Calcula as métricas
metricas_db_nominal = calcular_metricas(y_db, u_db, r)
metricas_dh_nominal = calcular_metricas(y_dh, u_dh, r)
metricas_db_robusto = calcular_metricas(y_db_r, u_db_r, r)
metricas_dh_robusto = calcular_metricas(y_dh_r, u_dh_r, r)

# Imprime os resultados de forma organizada
print("Métricas de Desempenho (Caso Nominal):")
imprimir_metricas_formatadas("Dead-beat", metricas_db_nominal)
imprimir_metricas_formatadas("Dahlin   ", metricas_dh_nominal)
print("\nMétricas de Desempenho (Teste de Robustez):")
imprimir_metricas_formatadas("Dead-beat", metricas_db_robusto)
imprimir_metricas_formatadas("Dahlin   ", metricas_dh_robusto)

# --- Gráficos ---
plt.style.use('seaborn-v0_8-whitegrid')

# Figura 1: Comparação no Caso Nominal
fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
fig1.suptitle('Desempenho dos Controladores (Caso Nominal)', fontsize=16)
ax1.plot(t, r, 'k--', label='Referência (r)')
ax1.plot(t, y_db, 'r-', label='Saída Dead-beat')
ax1.plot(t, y_dh, 'b-', label='Saída Dahlin')
ax1.plot(t, y_m, 'g:', label=f'Modelo Dahlin (τc={tau_c}s)', linewidth=2)
ax1.set_ylabel('Posição Angular (y)')
ax1.set_title('Resposta ao Degrau da Posição do Servomotor')
ax1.legend()
ax1.grid(True)
ax2.plot(t, u_db[:N], 'r-', label='Controle Dead-beat')
ax2.plot(t, u_dh[:N], 'b-', label='Controle Dahlin')
if usar_saturacao:
    ax2.axhline(y=u_max, color='k', linestyle='--', label=f'Saturação ({u_max})')
    ax2.axhline(y=u_min, color='k', linestyle='--')
ax2.set_xlabel('Tempo (s)')
ax2.set_ylabel('Sinal de Controle (u)')
ax2.set_title('Esforço de Controle')
ax2.legend()
ax2.grid(True)
plt.tight_layout(rect=[0, 0, 1, 0.96])

# Figura 2: Análise de Robustez
fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
fig2.suptitle(f'Análise de Robustez (Ganho da Planta +{int((K_real/K_planta-1)*100)}%)', fontsize=16)
ax3.plot(t, r, 'k--', label='Referência')
ax3.plot(t, y_db, label='Nominal', color='red', linestyle='--')
ax3.plot(t, y_db_r, label='Com Erro de Modelo', color='red', linestyle='-')
ax3.set_title('Controlador Dead-beat')
ax3.set_xlabel('Tempo (s)')
ax3.set_ylabel('Posição Angular (y)')
ax3.legend()
ax3.grid(True)
ax4.plot(t, r, 'k--', label='Referência')
ax4.plot(t, y_dh, label='Nominal', color='blue', linestyle='--')
ax4.plot(t, y_dh_r, label='Com Erro de Modelo', color='blue', linestyle='-')
ax4.set_title('Controlador Dahlin')
ax4.set_xlabel('Tempo (s)')
ax4.legend()
ax4.grid(True)
plt.tight_layout(rect=[0, 0, 1, 0.94])

plt.show()

