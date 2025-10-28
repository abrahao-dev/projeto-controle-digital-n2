# 🎛️ Controle Digital: Controlador Dahlin para Servomotor

[![Python](https://img.shields.io/badge/Python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Status](https://img.shields.io/badge/Status-Concluído-success.svg)]()

> **Projeto de Controle Digital** - Implementação e análise de um controlador Dahlin aplicado a um modelo de servomotor com validação de robustez paramétrica.

---

## 📋 Sumário

- [Visão Geral](#-visão-geral)
- [Motivação](#-motivação)
- [Modelo do Sistema](#-modelo-do-sistema)
- [Controlador Dahlin](#-controlador-dahlin)
- [Instalação e Execução](#-instalação-e-execução)
- [Resultados](#-resultados)
- [Conclusões](#-conclusões)
- [Tecnologias](#-tecnologias)
- [Autores](#-autores)
- [Licença](#-licença)

---

## 🎯 Visão Geral

Este projeto apresenta a **implementação, simulação e análise comparativa** de um controlador digital Dahlin aplicado a um servomotor de corrente contínua. O trabalho faz parte da disciplina de **Controle Digital (GR03707)** da Universidade São Francisco.

### Objetivos Principais

✅ Projetar um controlador digital que garanta:
- **Erro estacionário nulo** para referências tipo degrau
- **Resposta rápida** com mínimo overshoot
- **Robustez** a variações paramétricas da planta
- **Viabilidade prática** do sinal de controle (respeitando saturação)

### Por que Dahlin?

O controlador Dahlin foi escolhido por oferecer um **equilíbrio ideal** entre desempenho e robustez:

| Característica | Dead-Beat ❌ | Dahlin ✅ |
|----------------|--------------|-----------|
| Velocidade | Extremamente rápido | Rápido e ajustável |
| Esforço de controle | Muito alto (~40) | Moderado (~23) |
| Robustez | Baixa (instável com erros) | Alta (mantém estabilidade) |
| Saturação | Severa e prolongada | Controlada e breve |
| Aplicabilidade | Impraticável | Ideal para sistemas reais |

---

## 💡 Motivação

Servomotores são fundamentais em:
- 🤖 **Robótica industrial**
- 🏭 **Sistemas CNC**
- 📡 **Antenas de rastreamento**
- ⚙️ **Automação e posicionamento preciso**

Por possuírem um **polo integrador** (em $s=0$), apresentam resposta em rampa quando operados em malha aberta, evidenciando a necessidade crítica de um controlador digital robusto.

---

## 🔧 Modelo do Sistema

### Planta: Servomotor DC

O servomotor converte tensão elétrica em posição angular do eixo. O modelo simplificado (desprezando indutância) é:

$$G_p(s) = \frac{K}{s(\tau s + 1)} = \frac{1}{s(0.5s + 1)}$$

**Parâmetros da planta:**
- Ganho estático: $K = 1.0$
- Constante de tempo: $\tau_{planta} = 0.5$ s
- Sistema de 2ª ordem com integrador

### Discretização (ZOH)

- **Método:** Zero-Order Hold (ZOH)
- **Período de amostragem:** $T_s = 0.05$ s (20 Hz)
- **Coeficientes discretos:**
  - $\mathbf{a} = [1.0000, -1.9048, 0.9048]$
  - $\mathbf{b} = [0.0000, 0.0024, 0.0023]$
  - Atraso intrínseco: $j_0 = 1$ amostra
  - Coeficiente principal: $b_{lead} = 0.0024$

---

## 🎮 Controlador Dahlin

### Princípio de Funcionamento

O controlador Dahlin impõe uma **dinâmica de 1ª ordem** à malha fechada através de um modelo de referência:

$$G_m(z) = \frac{1 - \alpha}{1 - \alpha z^{-1}}, \quad \alpha = e^{-T_s/\tau_c}$$

### Parâmetros de Projeto

- **Constante de tempo desejada:** $\tau_c = 0.25$ s
- **Parâmetro do modelo:** $\alpha \approx 0.8187$
- **Justificativa:** $\tau_c < \tau_{planta}$ → resposta mais rápida que a natural

### Equação de Controle

O sinal de controle é calculado por inversão do modelo:

$$u[k-j_0] = \frac{y_m[k] - \sum_{i=1}^{n_a} (-a_i \cdot y[k-i]) - \sum_{j \neq j_0}^{n_b} (b_j \cdot u[k-j])}{b_{j_0}}$$

**Característica chave:** Introduz um polo integrador implícito em $z=1$, garantindo erro estacionário nulo.

---

## 🚀 Instalação e Execução

### Pré-requisitos

- Python 3.8 ou superior
- Bibliotecas: `numpy`, `matplotlib`, `scipy`

### Instalação

```bash
# Clone o repositório
git clone https://github.com/abrahao-dev/projeto-controle-digital-n2.git
cd projeto-controle-digital-n2

# Instale as dependências
pip install numpy matplotlib scipy
```

### Execução

```bash
python controlador_dahlin_servomotor.py
```

O script irá:
1. ✅ Simular os controladores Dead-beat e Dahlin
2. ✅ Calcular métricas de desempenho (IAE, ISE, overshoot)
3. ✅ Gerar 3 figuras de alta qualidade (300 DPI)
4. ✅ Salvar automaticamente em `figuras/`
5. ✅ Exibir os gráficos comparativos

---

## 📊 Resultados

### Caso Nominal

**Resposta ao degrau** com modelo perfeito e saturação em $\pm 12.0$:

| Métrica | Dead-beat | Dahlin |
|---------|-----------|--------|
| IAE | 0.3360 | **0.2694** ✅ |
| ISE | 0.2154 | **0.1921** ✅ |
| Overshoot (%) | 36.34 | **0.62%** ✅ |
| Sinal inicial u[0] | ~40.25 | ~22.61 |
| Tempo saturado | Extenso | Breve (~0.3s) |

**Análise:**
- ✅ **Dahlin:** Resposta suave, sem overshoot, esforço controlado
- ❌ **Dead-beat:** Saturação severa, overshoot alto, impraticável

### Teste de Robustez

**Ganho da planta real 25% superior** ao modelo ($K_{real} = 1.25$):

| Métrica | Dead-beat | Dahlin |
|---------|-----------|--------|
| Estabilidade | ❌ Oscilações permanentes | ✅ Mantém estabilidade |
| Overshoot (%) | ~40% (oscilatório) | ~12% (controlado) |
| IAE | 0.5393 | **0.3308** ✅ |
| Comportamento | Inaceitável | Excelente |

**Conclusão crítica:**
- ❌ **Dead-beat:** Torna-se **instável** com erro de 25% no ganho
- ✅ **Dahlin:** Mantém desempenho excelente, provando **alta robustez**

---

## 🏆 Conclusões

### Superioridade do Controlador Dahlin

1. **Viabilidade Prática** ✅
   - Esforço de controle gerenciável
   - Saturação breve e controlada
   - Implementável em hardware real

2. **Robustez Paramétrica** ✅
   - Estável com variações de até 25% no ganho
   - Degradação controlada de desempenho
   - Ideal para sistemas com incertezas

3. **Ajustabilidade** ✅
   - Parâmetro $\tau_c$ permite trade-off explícito
   - Velocidade vs. robustez configurável
   - Adaptável a diferentes especificações

4. **Desempenho em Regime** ✅
   - Erro estacionário nulo garantido
   - Resposta suave e previsível
   - Segue o modelo de referência com precisão

### Limitações do Dead-Beat

- ⚠️ Esforço de controle excessivo (~40.25)
- ⚠️ Saturação severa e prolongada
- ⚠️ Extremamente sensível a erros de modelo
- ⚠️ **Impraticável para aplicações reais**

### Trade-off Final

```
Rapidez extrema  🏎️  ←→  Robustez prática  🛡️
   Dead-beat             Dahlin (ESCOLHIDO)
```

---

## 🛠️ Tecnologias

- **Linguagem:** Python 3.8+
- **Bibliotecas:**
  - `numpy` - Computação numérica
  - `scipy.signal` - Processamento de sinais e discretização
  - `matplotlib` - Visualização de dados
- **Método de discretização:** Zero-Order Hold (ZOH)
- **Ambiente:** Jupyter Notebook / VS Code

---

## 👥 Autores

Projeto desenvolvido por alunos de **Engenharia de Computação** da **Universidade São Francisco** para a disciplina de **Controle Digital (GR03707)**.

**Equipe:**
- Bruno Ricci Zanoni
- Cauê Becker Rossi
- Giulio Passetti
- Kevin Balzan Lusiani
- Matheus Abrahão Martins Alvares (Líder)

**Professor:** Luiz Carlos de Freitas Júnior
**Semestre:** 2025/2
**Campus:** Bragança Paulista - Matutino

---

## 📚 Referências

1. FREITAS JR., Luiz Carlos de. **Notas de Aula – Controle Digital**. 2025.
2. NISE, Norman S. **Engenharia de Sistemas de Controle**. 8. ed. Rio de Janeiro: LTC, 2023.
3. DORF, Richard C.; BISHOP, Robert H. **Sistemas de Controle Modernos**. 14. ed. Rio de Janeiro: LTC, 2024.
4. OGATA, Katsuhiko. **Engenharia de Controle Moderno**. 5. ed. São Paulo: Pearson, 2010.
5. ÅSTRÖM, Karl J.; WITTENMARK, Björn. **Computer-Controlled Systems: Theory and Design**. 3. ed. Upper Saddle River: Prentice Hall, 1997.

---

## 📄 Licença

Este projeto é de código aberto para fins educacionais.

---

## 📞 Contato

Para dúvidas ou sugestões sobre o projeto, entre em contato através do [GitHub](https://github.com/abrahao-dev/projeto-controle-digital-n2/).

---

<div align="center">

**⭐ Se este projeto foi útil, deixe uma estrela!**

Desenvolvido com 💙 por estudantes de Engenharia de Computação da USF

</div>
