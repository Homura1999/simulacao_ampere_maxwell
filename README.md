# Corrente de Condução vs. Corrente de Deslocamento em Capacitores com Dielétricos Reais e a Lei de Ampère-Maxwell

Simulação computacional e validação experimental desenvolvidas como requisito da **3ª Avaliação (P3)** da disciplina **GCET1024 – Eletromagnetismo Aplicado (2026.2)**, ofertada pelo Centro de Ciências Exatas e Tecnológicas (CETEC) da **Universidade Federal do Recôncavo da Bahia (UFRB)**.

* **Docente:** Prof. Dr. Leonardo da Silva Lessa
* **Discentes:** Ana Laysa Carvalho dos Santos Lima; Daniel Santos da Silva; Geovane de Jesus Santos; Gustavo Vieira Guimarães Lima; Samuel Carvalho Oliveira

---

## Sobre o Projeto

Este repositório contém o algoritmo numérico em **Python 3** responsável por modelar, simular e validar a competição entre a densidade de corrente de condução ($\mathbf{J}_c$) e a densidade de corrente de deslocamento ($\mathbf{J}_d = \partial\mathbf{D}/\partial t$) em um capacitor de placas paralelas circulares preenchido com três dielétricos reais distintos:
1. **FR-4** (Laminado Epóxi, 23 °C)
2. **Baquelite** (Resina Fenólica, 25 °C)
3. **Água Destilada** (20 °C)

### Funcionalidades Implementadas
* **Varredura Espectral (1 Hz a 10 GHz):** Cálculo vetorizado em malha logarítmica de 2.500 pontos comparando o **Modelo A** (puramente condutivo, $\vert{}J_c\vert{}/\vert{}J_d\vert{} = \sigma / (\omega\varepsilon)$) e o **Modelo B** (tangente de perdas total, incluindo patamar dipolar constante para sólidos e relaxação dipolar de Debye segundo a Recomendação ITU-R P.527-5 para a água destilada), além da determinação exata da frequência de transição ($f_c$).
* **Simulação no Domínio do Tempo:** Avaliação das ondas senoidais $I_c(t)$ e $I_d(t)$ ao longo de dois ciclos completos na frequência de transição ($f = f_c$), evidenciando a igualdade de amplitudes e a defasagem de $90^\circ$ ($\pi/2\ \text{rad}$).
* **Perfil Radial do Campo Magnético ($\vert{}H_\varphi(r)\vert{}$):** Cálculo fasorial da componente azimutal do campo magnético à frequência de $1\ \text{MHz}$ no interior ($0 \le r \le a$) e no exterior ($a < r \le 3a$) do capacitor, garantindo a captura do pico analítico exato na interface $r = a = 20\ \text{mm}$.
* **Validação Quantitativa:** Confronto automatizado contra 12 pontos de referência de datasheets (Isola 370HR) e literatura técnica (Hayt Jr. & Buck; Sadiku; ITU-R P.527-5), computando o Erro Relativo Percentual ($e_{\text{rel}}$) e a Raiz do Erro Quadrático Médio (RMSE) tanto para o conjunto global ($N = 12$) quanto para os pontos independentes da calibração ($N = 7$).
* **Exportação Gráfica:** Geração automatizada das 4 figuras do relatório técnico em resolução de **300 dpi**.

## Como Executar em Qualquer Máquina

### 1. Requisitos do Sistema
* **Python 3.10 ou superior** instalado (com `pip` habilitado no PATH).
* Acesso à internet apenas na primeira execução para instalação das dependências.

### 2. Clonar o Repositório
Abra o terminal (Prompt de Comando, PowerShell ou Bash) e execute:
```bash
git clone [https://github.com/Homura1999/simulacao_ampere_maxwell.git](https://github.com/Homura1999/simulacao_ampere_maxwell.git)
cd simulacao_ampere_maxwell

Com o ambiente virtual ativado, instale as bibliotecas necessárias:
pip install -r requirements.txt

Rode o script principal a partir da pasta raiz do projeto:
python simulacao_ampere_maxwell.py
---

## Estrutura de Arquivos

```text
├── simulacao_ampere_maxwell.py          # Script principal (cálculo, validação e plotagem)
├── README.md                            # Documentação do projeto
├── .gitignore                           # Arquivos temporários ignorados pelo Git
├── figura1_correntes_temporais.png      # Saída: ondas Ic(t) e Id(t) em f = fc (300 dpi)
├── figura2_perfil_radial_H.png          # Saída: perfil radial |H_phi(r)| a 1 MHz (300 dpi)
├── figura3_varredura_espectral.png      # Saída: Modelos A e B de 1 Hz a 10 GHz (300 dpi)
└── figura4_validacao_experimental.png   # Saída: comparação Modelos A/B vs. datasheets (300 dpi)