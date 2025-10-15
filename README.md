# Controle Digital: Comparação entre Dead-beat e Dahlin para um Servomotor

Este repositório contém a simulação em Python para o projeto da disciplina de Controle Digital, comparando o desempenho dos controladores **Dead-beat** e **Dahlin** aplicados a um modelo de servomotor.

## 1. Visão Geral do Projeto

O objetivo deste trabalho é analisar, simular e comparar dois controladores digitais clássicos projetados por síntese direta (inversão do modelo). A análise foca na resposta ao degrau, esforço de controle e, crucialmente, na robustez dos controladores a erros de modelagem da planta.

- **Planta:** Servomotor de corrente contínua, modelado como um sistema de 2ª ordem com integrador.
- **Controladores:**
  1.  **Dead-beat:** Busca a resposta mais rápida possível, atingindo a referência no número mínimo de amostras.
  2.  **Dahlin:** Busca impor uma dinâmica de primeira ordem à malha fechada, permitindo um controle mais suave e ajustável.

## 2. Modelo do Sistema

A planta escolhida foi um servomotor, cuja função de transferência simplificada (tensão de entrada para posição de saída) é dada por:

$$ G(s) = \frac{K}{\tau s^2 + s} = \frac{K/\tau}{s(s + 1/\tau)} $$

Para esta simulação, foram utilizados os seguintes parâmetros:
- Ganho do Processo (`K`): **1.0**
- Constante de Tempo (`τ`): **0.5 s**

O sistema foi discretizado usando um **Retentor de Ordem Zero (ZOH)** com um período de amostragem $T_s = 0.05$ segundos (frequência de 20 Hz).

## 3. Requisitos e Execução

### Pré-requisitos

O script foi desenvolvido em Python 3. As seguintes bibliotecas são necessárias:
- `numpy`
- `matplotlib`
- `scipy`

Você pode instalar todas as dependências com o seguinte comando:
```bash
pip install numpy matplotlib scipy
```

### Como Executar

Para rodar a simulação e gerar os gráficos de desempenho, basta executar o arquivo principal:

```bash
python simulacao_servomotor.py
```

O script irá imprimir as métricas de desempenho no terminal e exibir duas janelas com os gráficos dos resultados.

## 4. Análise dos Resultados

A simulação foi dividida em dois cenários principais:

### Cenário 1: Caso Nominal

Neste caso, o modelo utilizado pelo controlador é uma representação perfeita da planta real.

![Desempenho no Caso Nominal](image_3a86cd.png)

- **Controlador Dead-beat (vermelho):** Apresenta uma resposta extremamente rápida, mas com um overshoot significativo (~36%) devido à saturação do atuador. O sinal de controle é agressivo e oscilatório.
- **Controlador Dahlin (azul):** Mostra uma resposta suave, sem overshoot, seguindo de perto o modelo de referência de primeira ordem (linha pontilhada verde). O esforço de controle é menor e estabiliza mais rapidamente.

### Cenário 2: Teste de Robustez

Para avaliar a robustez, o ganho da planta real foi aumentado em **25%** (`K_real = 1.25`), enquanto os controladores continuaram operando com o modelo nominal (`K_planta = 1.0`).

![Análise de Robustez](image_3a8423.png)

- **Controlador Dead-beat:** Torna-se instável. A saída entra em uma oscilação permanente (ciclo limite) e nunca converge para a referência. Isso demonstra sua alta sensibilidade a erros de modelagem.
- **Controlador Dahlin:** Mantém um excelente desempenho, com a resposta sendo quase idêntica ao caso nominal. O overshoot aumenta minimamente (~1.6%), provando sua alta robustez a incertezas nos parâmetros da planta.

### Métricas de Desempenho

A tabela abaixo resume os resultados quantitativos obtidos:

| Métrica         | Dead-beat (Nominal) | Dahlin (Nominal) | Dead-beat (Robustez) | Dahlin (Robustez) |
| --------------- | ------------------- | ---------------- | -------------------- | ----------------- |
| IAE             | 0.3360              | 0.2694           | 0.5393               | 0.2803            |
| ISE             | 0.2154              | 0.1921           | 0.1924               | 0.1810            |
| Overshoot (%)   | 36.34               | 0.62             | 25.77 (oscilatório)  | 1.62              |
| Max Sinal `|u|` | 12.00               | 12.00            | 12.00                | 12.00             |

## 5. Conclusão

A simulação confirma o clássico *trade-off* entre rapidez e robustez.

O controlador **Dead-beat**, embora teoricamente o mais rápido, mostra-se inadequado para aplicações práticas onde o modelo da planta nunca é perfeito, devido à sua fragilidade e alto esforço de controle.

O **controlador Dahlin** emerge como a escolha superior. Ele oferece um desempenho suave, previsível e, mais importante, **robusto** a variações nos parâmetros do sistema. A capacidade de ajustar a velocidade da resposta através do parâmetro $\tau_c$ o torna flexível e ideal para implementações em sistemas reais.

---
*Projeto desenvolvido para a disciplina de Controle Digital, Universidade São Francisco.*
