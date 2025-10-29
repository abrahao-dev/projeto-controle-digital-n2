# -*- coding: utf-8 -*-
"""
Relatório de Projeto – Controle Digital (N2)
Simulação e Comparação de Controladores Dead-beat e Dahlin para um Servomotor.

Autores:
    - Bruno Ricci Zanoni
    - Cauê Becker Rossi
    - Giulio Passetti
    - Kevin Balzan Lusiani
    - Matheus Abrahão Martins Alvares

Data: 22/10/2025
Disciplina: Controle Digital - GR03707
Professor: Luiz Carlos de Freitas Júnior
Universidade São Francisco - Campus Bragança Paulista - Matutino

Este script implementa e compara dois controladores digitais aplicados a um
modelo de servomotor. A análise inclui a resposta ao degrau no caso nominal
e um teste de robustez a variações nos parâmetros da planta.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
import os

# =============================================================================
# 1. PARÂMETROS DA PLANTA E DA SIMULAÇÃO
# =============================================================================

# Parâmetros da planta contínua G(s) = K / (s * (tau*s + 1))
# Para G(s) = 2 / (s^2 + 2s) = 2 / (s*(s+2)), temos:
# 1/tau = 2  => tau = 0.5
# K/tau = 2  => K = 1.0

# K_planta: Ganho estático da planta (relação entre saída e entrada em regime permanente)
K_planta = 1.0

# tau_planta: Constante de tempo da planta (tau, τ) - determina a velocidade de resposta natural
#             Tempo necessário para a resposta atingir ~63% do valor final
#             Unidade: segundos
tau_planta = 0.5

# Ts: Período de amostragem (Sampling Time) - intervalo entre amostras discretas
#     Define a taxa de atualização do controlador digital
#     Unidade: segundos
Ts = 0.05

# Parâmetros da simulação
N = 250  # Número de amostras para simular (equivalente a 12.5s)
t = np.arange(N) * Ts  # Vetor de tempo em segundos

# r: Sinal de referência (setpoint) - valor desejado que queremos alcançar
#    Neste caso: degrau unitário (mudança instantânea de 0 para 1)
r = np.ones(N)

# Saturação do atuador (sinal de controle u[k])
# Limites físicos do motor - valores máximos e mínimos que o atuador pode aplicar
usar_saturacao = True
u_min, u_max = -12.0, 12.0

# tau_c: Constante de tempo do controlador de Dahlin (τc, TC)
#        Define quão rápida será a resposta em malha fechada
#        Valor maior = resposta mais lenta e suave (mais robusta a erros de modelo)
#        Valor menor = resposta mais rápida e agressiva (menos robusta)
#        Unidade: segundos
tau_c = 0.25

# Criar diretório para salvar figuras
os.makedirs('figuras', exist_ok=True)

print("="*70)
print("   SIMULAÇÃO DE CONTROLE DIGITAL - CONTROLADOR DAHLIN")
print("   Universidade São Francisco - Controle Digital (GR03707)")
print("="*70)
print(f"\n[PARÂMETROS DA SIMULAÇÃO]")
print(f"  Período de Amostragem (Ts - Sampling Time): {Ts*1000:.1f} ms")
print(f"  Constante de Tempo da Planta (τ, tau): {tau_planta} s")
print(f"  Constante de Tempo do Controlador Dahlin (τc, tau_c): {tau_c} s")
print(f"  Saturação do atuador: [{u_min}, {u_max}]")
print(f"  Tempo total de simulação: {N*Ts:.1f} s ({N} amostras)")
print("="*70)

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

print("\n[PLANTA DISCRETIZADA - Modelo do Controlador]")
print(f"  a = {np.round(a, 4)}")
print(f"  b = {np.round(b, 4)}")
print(f"  Atraso intrínseco (j0): {j0} amostras")
print(f"  Coeficiente principal (b_lead): {b_lead:.4f}")
print(f"  Modelo discreto: G(z) válido para Ts = {Ts} s")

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
# alpha (α): Fator de decaimento exponencial do modelo de referência de Dahlin
#            Calcula-se como e^(-Ts/τc), onde:
#            - Ts é o período de amostragem
#            - tau_c (τc) é a constante de tempo desejada em malha fechada
#            Valores próximos de 1 = resposta mais lenta
#            Valores próximos de 0 = resposta mais rápida
alpha = np.exp(-Ts / tau_c)

# y_m: Saída do modelo de referência (trajetória desejada suavizada)
#      O controlador tenta fazer a planta seguir esta trajetória
y_m = np.zeros(N)

# y_dh: Saída real da planta com controlador Dahlin
# u_dh: Sinal de controle gerado pelo controlador Dahlin
y_dh, u_dh = np.zeros(N), np.zeros(N + j0)

for k in range(N):
    # Atualiza o modelo de referência (filtro de primeira ordem)
    y_m[k] = alpha * (y_m[k - 1] if k > 0 else 0) + (1 - alpha) * r[k]
    u_val = calcular_sinal_controle(y_m[k], y_dh, u_dh, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_dh[k - j0] = u_val
    y_dh[k] = simular_passo_planta(y_dh, u_dh, k, a, b)

# =============================================================================
# 5. SIMULAÇÃO - RESPOSTA À RAMPA
# =============================================================================

# Referência: rampa unitária r(t) = t
r_rampa = t / 1.0  # Rampa com inclinação 1 (rad/s)

# --- Controlador Dahlin com entrada rampa ---
y_m_rampa = np.zeros(N)
y_dh_rampa, u_dh_rampa = np.zeros(N), np.zeros(N + j0)
for k in range(N):
    y_m_rampa[k] = alpha * (y_m_rampa[k - 1] if k > 0 else 0) + (1 - alpha) * r_rampa[k]
    u_val = calcular_sinal_controle(y_m_rampa[k], y_dh_rampa, u_dh_rampa, k, a, b, j0, b_lead)
    if usar_saturacao:
        u_val = np.clip(u_val, u_min, u_max)
    if k - j0 >= 0:
        u_dh_rampa[k - j0] = u_val
    y_dh_rampa[k] = simular_passo_planta(y_dh_rampa, u_dh_rampa, k, a, b)

# Cálculo do erro em regime permanente (após transitório)
idx_regime = int(2.0 / Ts)  # Considera regime após 2 segundos
erro_medio_rampa = 0.0  # Valor padrão caso idx_regime >= N

if idx_regime < N:
    erro_rampa = r_rampa[idx_regime:] - y_dh_rampa[idx_regime:]
    erro_medio_rampa = np.mean(erro_rampa)
    print(f"\n[RESPOSTA À RAMPA - Dahlin]")
    print(f"  Erro médio em regime permanente (após {2.0}s): {erro_medio_rampa:.4f} rad")
    print(f"  Erro esperado para sistema tipo 1: constante (finito)")

# =============================================================================
# 6. ANÁLISE DE ROBUSTEZ (PLANTA REAL != MODELO)
# =============================================================================

# Simula um erro de modelagem: ganho da planta real é 25% superior
K_real = K_planta * 1.25
num_cont_real = [K_real / tau_planta]
den_cont_real = [1.0, 1 / tau_planta, 0.0]
num_d_real, den_d_real, _ = signal.cont2discrete((num_cont_real, den_cont_real), Ts, method='zoh')
b_real = np.squeeze(num_d_real)
a_real = np.squeeze(den_d_real)
if abs(a_real[0] - 1.0) > 1e-9:
    b_real /= a_real[0]
    a_real /= a_real[0]

print("\n" + "="*70)
print("[ANÁLISE DE ROBUSTEZ - Teste de Descasamento de Modelo]")
print(f"  Ganho do modelo (controlador): K = {K_planta:.2f}")
print(f"  Ganho da planta real: K_real = {K_real:.2f} (+{int((K_real/K_planta-1)*100)}%)")
print(f"  Objetivo: Avaliar desempenho com erro paramétrico")
print("="*70)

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
# 7. CÁLCULO DE MÉTRICAS E VISUALIZAÇÃO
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
print("\n" + "="*70)
print("[MÉTRICAS DE DESEMPENHO - Caso Nominal]")
print("="*70)
imprimir_metricas_formatadas("  Dead-beat", metricas_db_nominal)
print()
imprimir_metricas_formatadas("  Dahlin   ", metricas_dh_nominal)

print("\n" + "="*70)
print("[MÉTRICAS DE DESEMPENHO - Teste de Robustez (K_real = 1.25*K)]")
print("="*70)
imprimir_metricas_formatadas("  Dead-beat", metricas_db_robusto)
print()
imprimir_metricas_formatadas("  Dahlin   ", metricas_dh_robusto)
print("="*70)

# --- Gráficos ---
print("\n[GERANDO GRÁFICOS...]")
plt.style.use('seaborn-v0_8-whitegrid')

# Figura 1: Comparação no Caso Nominal (para Figura 1 e 3 do relatório)
fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
fig1.suptitle('Desempenho dos Controladores (Caso Nominal)', fontsize=16, fontweight='bold')

# Subplot superior - Resposta ao degrau
ax1.plot(t, r, 'k--', label='Referência (r)', linewidth=2)
ax1.plot(t, y_db, 'r-', label='Saída Dead-beat', linewidth=1.5, alpha=0.8)
ax1.plot(t, y_dh, 'b-', label='Saída Dahlin', linewidth=1.5)
ax1.plot(t, y_m, 'g:', label=f'Modelo Dahlin (τc={tau_c}s)', linewidth=2.5)
ax1.set_ylabel('Posição Angular (y)', fontsize=11)
ax1.set_title('Resposta ao Degrau da Posição do Servomotor', fontsize=12)
ax1.legend(loc='best', fontsize=10)
ax1.grid(True, alpha=0.3)
ax1.set_ylim([-0.1, 1.5])

# Subplot inferior - Esforço de controle
ax2.plot(t, u_db[:N], 'r-', label='Controle Dead-beat', linewidth=1.5, alpha=0.8)
ax2.plot(t, u_dh[:N], 'b-', label='Controle Dahlin', linewidth=1.5)
if usar_saturacao:
    ax2.axhline(y=u_max, color='k', linestyle='--', linewidth=1.5, label=f'Saturação (±{u_max})')
    ax2.axhline(y=u_min, color='k', linestyle='--', linewidth=1.5)
ax2.set_xlabel('Tempo (s)', fontsize=11)
ax2.set_ylabel('Sinal de Controle (u)', fontsize=11)
ax2.set_title('Esforço de Controle', fontsize=12)
ax2.legend(loc='best', fontsize=10)
ax2.grid(True, alpha=0.3)
plt.tight_layout(rect=[0, 0, 1, 0.96])

# Salvar figura 1 (usada como Figura 1 e 3 no relatório)
fig1.savefig('figuras/resposta_nominal.png', dpi=300, bbox_inches='tight')
fig1.savefig('figuras/comparacao_deadbeat.png', dpi=300, bbox_inches='tight')
print("  ✓ Figura 1 salva: figuras/resposta_nominal.png")
print("  ✓ Figura 3 salva: figuras/comparacao_deadbeat.png (mesma imagem)")

# Figura 2: Análise de Robustez
fig2, (ax3, ax4) = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
fig2.suptitle(f'Análise de Robustez (Ganho da Planta +{int((K_real/K_planta-1)*100)}%)',
              fontsize=16, fontweight='bold')

# Subplot esquerdo - Dead-beat
ax3.plot(t, r, 'k--', label='Referência', linewidth=2)
ax3.plot(t, y_db, label='Nominal', color='red', linestyle='--', linewidth=1.5, alpha=0.7)
ax3.plot(t, y_db_r, label='Com Erro de Modelo', color='red', linestyle='-', linewidth=2)
ax3.set_title('Controlador Dead-beat', fontsize=12)
ax3.set_xlabel('Tempo (s)', fontsize=11)
ax3.set_ylabel('Posição Angular (y)', fontsize=11)
ax3.legend(loc='best', fontsize=10)
ax3.grid(True, alpha=0.3)
ax3.set_ylim([-0.1, 1.5])

# Subplot direito - Dahlin (usado no relatório como Figura 2)
ax4.plot(t, r, 'k--', label='Referência', linewidth=2)
ax4.plot(t, y_dh, label='Nominal', color='blue', linestyle='--', linewidth=1.5, alpha=0.7)
ax4.plot(t, y_dh_r, label='Com Erro de Modelo', color='blue', linestyle='-', linewidth=2)
ax4.set_title('Controlador Dahlin', fontsize=12)
ax4.set_xlabel('Tempo (s)', fontsize=11)
ax4.legend(loc='best', fontsize=10)
ax4.grid(True, alpha=0.3)
plt.tight_layout(rect=[0, 0, 1, 0.94])

# Salvar figura 2 completa
fig2.savefig('figuras/robustez_completa.png', dpi=300, bbox_inches='tight')
print("  ✓ Robustez completa salva: figuras/robustez_completa.png")

# Salvar apenas subplot do Dahlin (Figura 2 do relatório)
# Criar figura individual para Dahlin
fig3, ax5 = plt.subplots(figsize=(8, 6))
ax5.plot(t, r, 'k--', label='Referência', linewidth=2)
ax5.plot(t, y_dh, label='Nominal', color='blue', linestyle='--', linewidth=1.5, alpha=0.7)
ax5.plot(t, y_dh_r, label='Com Erro de Modelo (+25% ganho)', color='blue', linestyle='-', linewidth=2)
ax5.set_title('Análise de Robustez - Controlador Dahlin\n(Ganho da Planta +25%)',
              fontsize=13, fontweight='bold')
ax5.set_xlabel('Tempo (s)', fontsize=11)
ax5.set_ylabel('Posição Angular (y)', fontsize=11)
ax5.legend(loc='best', fontsize=10)
ax5.grid(True, alpha=0.3)
ax5.set_ylim([-0.1, 1.5])
plt.tight_layout()
fig3.savefig('figuras/robustez_dahlin.png', dpi=300, bbox_inches='tight')
print("  ✓ Figura 2 salva: figuras/robustez_dahlin.png")

# Figura 4: Resposta à Rampa - Dahlin
fig4, (ax6, ax7) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
fig4.suptitle('Resposta à Rampa Unitária - Controlador Dahlin', fontsize=16, fontweight='bold')

# Subplot superior - Posição (saída vs referência)
ax6.plot(t, r_rampa, 'k--', label='Referência (rampa)', linewidth=2)
ax6.plot(t, y_dh_rampa, 'b-', label='Saída Dahlin', linewidth=1.5)
ax6.plot(t, y_m_rampa, 'g:', label=f'Modelo Dahlin (τc={tau_c}s)', linewidth=2.5)
ax6.set_ylabel('Posição Angular (y) [rad]', fontsize=11)
ax6.set_title('Rastreamento de Rampa Unitária', fontsize=12)
ax6.legend(loc='best', fontsize=10)
ax6.grid(True, alpha=0.3)

# Subplot inferior - Erro de rastreamento
erro_rampa_plot = r_rampa - y_dh_rampa
ax7.plot(t, erro_rampa_plot, 'r-', label='Erro (r - y)', linewidth=1.5)
ax7.axhline(y=0, color='k', linestyle='--', linewidth=1, alpha=0.5)
if idx_regime < N:
    ax7.axhline(y=erro_medio_rampa, color='b', linestyle=':', linewidth=2,
                label=f'Erro médio em regime: {erro_medio_rampa:.4f} rad')
    ax7.axvline(x=t[idx_regime], color='g', linestyle='--', linewidth=1, alpha=0.5,
                label='Início do regime permanente')
ax7.set_xlabel('Tempo (s)', fontsize=11)
ax7.set_ylabel('Erro de Rastreamento [rad]', fontsize=11)
ax7.set_title('Erro em Regime Permanente (Sistema Tipo 1)', fontsize=12)
ax7.legend(loc='best', fontsize=10)
ax7.grid(True, alpha=0.3)
plt.tight_layout(rect=[0, 0, 1, 0.96])
fig4.savefig('figuras/resposta_rampa.png', dpi=300, bbox_inches='tight')
print("  ✓ Figura rampa salva: figuras/resposta_rampa.png")

print("\n" + "="*70)
print("[SIMULAÇÃO CONCLUÍDA COM SUCESSO]")
print("  • Todas as figuras foram salvas no diretório 'figuras/'")
print("  • Métricas calculadas e exibidas acima")
print("  • Código disponível em: https://github.com/abrahao-dev/projeto-controle-digital-n2/")
print("="*70)

plt.show()
