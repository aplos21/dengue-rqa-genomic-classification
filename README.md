# RQA: análise e classificação de sequências genômicas do vírus da dengue

Reimplementação modularizada e atualizada (Python 3 / NumPy / Scikit-Learn) da pesquisa publicada nos **Anais do XVIII Congresso Brasileiro de Informática em Saúde (CBIS 2021)**, desenvolvida no Instituto de Computação da Universidade Federal do Amazonas (**IComp/UFAM**) no âmbito do **Projeto SUPER (Samsung-UFAM)**.

> **Referência Original:** Souza, M. M.; Souza, L. R.; Colonna, J. G. *RQA análise e classificação de sequências genômicas do vírus da dengue*. Anais do XVIII CBIS, pp. 184–191, 2021.

---

## Contexto Biológico e Base de Dados (`data/E_protein.csv`)

A **Proteína E** (envelope) é o principal componente glicoproteico na superfície do vírus da dengue, atuando diretamente na ligação aos receptores celulares e na resposta imunológica do hospedeiro.

O conjunto de dados real coletado via **NCBI** contém **271 sequências únicas de códons de RNA** da Proteína E (com comprimento entre 429 e 495 códons e mediana de 495), distribuídas entre os quatro sorotipos virais e dois desfechos clínicos:

| Sorotipo | Dengue Clássica | Dengue Severa | Total |
| :--- | :---: | :---: | :---: |
| **DENV-1** | 59 | 9 | 68 |
| **DENV-2** | 56 | 49 | 105 |
| **DENV-3** | 66 | 21 | 87 |
| **DENV-4** | 9 | 2 | 11 |
| **Total Geral** | **190** | **81** | **271** |

---

## Metodologia Matemática: Do RNA ao Espaço de Recorrência

### 1. Matriz de Recorrência Discreta (*Recurrence Plot* - RP)
Adaptando o formalismo de Eckmann et al. para séries simbólicas discretas, cada sequência de $N$ códons é mapeada em uma matriz quadrada binária $X \in \{0, 1\}^{N \times N}$:

$$x_{ij} = \begin{cases} 1, & \text{se } \text{códon}_i = \text{códon}_j \\ 0, & \text{caso contrário} \end{cases}$$

![Recurrence Plot da Proteína E](outputs/recurrence_plot_denv.png)

### 2. Extração de Atributos RQA (`v = [RR, DET, L, LAM]`)
Desconsiderando a diagonal principal trivial ($i = j$), cada sequência é transformada em um vetor numérico de 4 características dinâmicas não lineares:

| Métrica | Sigla | Média ± DP (Base Real) | Interpretação Genômica |
| :--- | :---: | :---: | :--- |
| **Taxa de Recorrência** | `RR` | `0.0217 ± 0.0006` | Densidade global de repetição de códons ao longo da Proteína E. |
| **Determinismo** | `DET` | `0.0497 ± 0.0051` | Fração de pontos recorrentes organizados em **linhas diagonais** (motivos conservados repetidos em sequência). |
| **Comprimento Médio Diagonal** | `L` | `2.0329 ± 0.0244` | Extensão média dos blocos conservados de códons que se repetem. |
| **Liminaridade** | `LAM` | `0.0514 ± 0.0216` | Fração de pontos recorrentes em **estruturas verticais** (regiões de baixa variabilidade local). |

---

## Evolução Experimental: CBIS 2021 vs. Reimplementação 2026

Na atualização de 2026, foram introduzidas três melhorias de engenharia e rigor estatístico sobre os dados reais:
1. **Extração Vetorizada (`NumPy`):** Cálculo matricial do *Recurrence Plot* e extração de linhas diagonais/verticais via *run-length encoding*.
2. **Validação Estratificada (`StratifiedKFold = 10`):** Preservação da proporção exata das classes (190 Clássica vs. 81 Severa) em todas as dobras de validação.
3. **Padronização de Escala (`StandardScaler`):** Como `L` ($\approx 2.03$) possui magnitude ~100x superior a `RR` ($\approx 0.02$), a normalização Z-score eliminou o viés de escala em classificadores baseados em margem e distância, elevando o **SVM (RBF)** de `0.53` para **`0.756`** de ROC-AUC.

### Comparativo de Desempenho (10-Fold Cross-Validation)

| Classificador | ROC-AUC (2026 Stratified + Scaler) | PR-AUC | F1-Score | ROC-AUC Original (CBIS 2021) |
| :--- | :---: | :---: | :---: | :---: |
| **SVM (RBF Kernel)** | **0.756 ± 0.096** | 0.574 | 0.323 | 0.53 ± 0.24 |
| **kNN ($k = 3$)** | **0.742 ± 0.112** | 0.522 | **0.543** | 0.52 ± 0.17 |
| **Random Forest** | **0.736 ± 0.087** | **0.586** | 0.441 | **0.77 ± 0.13** |
| **AdaBoost** | 0.679 ± 0.087 | 0.503 | 0.325 | 0.53 ± 0.19 |
| **Naive Bayes** | 0.677 ± 0.085 | 0.494 | 0.186 | 0.59 ± 0.23 |
| **Gradient Boosting** | 0.657 ± 0.093 | 0.499 | 0.411 | — |
| **Decision Tree** | 0.605 ± 0.090 | 0.387 | 0.439 | 0.45 ± 0.13 |

![Curva ROC 10-Fold Stratified](outputs/roc_curve_rf_2026.png)

---

## Estrutura do Repositório

```text
dengue-rqa-genomic-classification/
├── data/
│   ├── E_protein.csv                     # 271 sequências reais de códons da Proteína E (NCBI)
│   └── rqa_features_extracted.csv        # Vetores RQA extraídos [RR, DET, L, LAM]
├── notebooks/
│   └── 01_dengue_rqa_genomic_classification.ipynb
├── outputs/
│   ├── recurrence_plot_denv.png          # Matriz RP de códons (150 códons)
│   └── roc_curve_rf_2026.png             # Curva ROC 10-Fold Stratified
├── requirements.txt
└── README.md
