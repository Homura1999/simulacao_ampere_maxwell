# ==========================================================================
# GCET1024 - Eletromagnetismo Aplicado (UFRB / CETEC - 2026.2)
#Trabalho Computacional P3 - Tema 02: Corrente de Condução vs. Corrente de   Deslocamento em Capacitores com Dielétricos Reais e a Lei de Ampère-Maxwell
# Autor(es): Ana Laysa Carvalho dos Santos Lima – Matrícula nº 2022203934 |  Daniel Santos da Silva – Matrícula nº 2023110230 | Geovane de Jesus Santos – Matrícula nº 2021113019  |  Gustavo Vieira Guimarães Lima – Matrícula nº 2026201740 |  Samuel Carvalho Oliveira – Matrícula nº 2022204744
# Ambiente: Python 3
# ==========================================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==============================================================================
# 1. CONSTANTES FUNDAMENTAIS NO SISTEMA INTERNACIONAL
# ==============================================================================
EPS_0 = 8.854187817e-12  # Permissividade eletrica do vacuo [F/m]

# ==============================================================================
# 2. PARAMETROS FISICOS, GEOMETRICOS E NUMERICOS
# ==============================================================================
geometria = {
    "raio_a": 2.00e-2,  # Raio das placas circulares [m]
    "dist_d": 1.60e-3,  # Separacao entre as placas [m]
    "V0": 10.0,         # Amplitude da tensao senoidal aplicada [V]
}
geometria["area_A"] = np.pi * (geometria["raio_a"] ** 2)
geometria["E0"] = geometria["V0"] / geometria["dist_d"]

materiais = {
    "FR-4": {
        "nome": "FR-4 (Laminado Epoxi)",
        "cor": "#1f77b4",
        "eps_r": 4.40,
        "sigma": 3.00e-10,       # Condutividade DC [S/m]
        "tan_d_patamar": 0.016,  # Perda dipolar constante (Isola 370HR)
    },
    "Baquelite": {
        "nome": "Baquelite (Fenolico)",
        "cor": "#d95f02",
        "eps_r": 4.90,
        "sigma": 1.00e-9,        # Condutividade DC [S/m]
        "tan_d_patamar": 0.035,  # Perda dipolar constante (Hayt & Buck)
    },
    "Agua_Destilada": {
        "nome": "Agua Destilada",
        "cor": "#1b9e77",
        "eps_r": 80.0,           # Permissividade estatica eps_s (20 C)
        "sigma": 2.00e-4,        # Condutividade ionica DC [S/m]
        "eps_inf": 5.2,          # Permissividade optica (ITU-R P.527-5)
        "tau_debye": 9.36e-12,   # Tempo de relaxacao dipolar a 20 C [s]
    },
}

# Malha espectral: 1,0 Hz a 10 GHz (2.500 pontos logaritmicos)
f_espectral = np.logspace(0, 10, 2500)


# ==============================================================================
# 3. FUNCOES DO MODELO ELETROMAGNETICO
# ==============================================================================
def calcular_modelo_a(eps_r, sigma, f_array):
    """
    Modelo A (puramente condutivo): calcula |Jc|/|Jd| = sigma/(omega*eps)
    e a frequencia de transicao fc = sigma/(2*pi*eps).
    """
    eps = EPS_0 * eps_r
    omega = 2.0 * np.pi * f_array
    razao_J = sigma / (omega * eps)
    fc = sigma / (2.0 * np.pi * eps)
    return razao_J, fc


def calcular_modelo_b(chave, props, f_array):
    """
    Modelo B (tangente de perdas total, Eq. 23): combina conduao DC e
    polarizacao dipolar (patamar constante para solidos; Debye para agua).
    """
    omega = 2.0 * np.pi * f_array
    if chave in ("FR-4", "Baquelite"):
        eps = EPS_0 * props["eps_r"]
        termo_cond = props["sigma"] / (omega * eps)
        return termo_cond + props["tan_d_patamar"]

    # Relaxacao de Debye para a Agua Destilada (ITU-R P.527-5)
    eps_s = props["eps_r"]
    eps_inf = props["eps_inf"]
    tau = props["tau_debye"]
    eps_1 = eps_inf + (eps_s - eps_inf) / (1.0 + (omega * tau) ** 2)
    eps_2_dip = ((eps_s - eps_inf) * omega * tau) / (
        1.0 + (omega * tau) ** 2
    )
    eps_2_total = eps_2_dip + props["sigma"] / (omega * EPS_0)
    return eps_2_total / eps_1


def simular_dominio_tempo(eps_r, sigma, geom, freq_op, ciclos=2, n_pts=1000):
    """
    Simula V(t), Ic(t) e Id(t) para excitacao V(t) = V0 * sin(omega * t),
    evidenciando a defasagem de 90 graus entre Ic(t) e Id(t).
    """
    eps = EPS_0 * eps_r
    omega = 2.0 * np.pi * freq_op
    periodo_T = 1.0 / freq_op
    t = np.linspace(0.0, ciclos * periodo_T, n_pts)

    G = (sigma * geom["area_A"]) / geom["dist_d"]
    C = (eps * geom["area_A"]) / geom["dist_d"]

    V_t = geom["V0"] * np.sin(omega * t)
    Ic_t = G * V_t
    Id_t = C * geom["V0"] * omega * np.cos(omega * t)
    return t, V_t, Ic_t, Id_t


def calcular_perfil_radial_H(
    eps_r, sigma, geom, freq_op=1e6, r_max_fator=3.0, n_pts=600
):
    """
    Calcula o perfil radial do modulo do campo magnetico |H_phi(r)|
    para r <= a e r > a em f = 1 MHz (ate r = 60 mm, incluindo r = a exato).
    """
    eps = EPS_0 * eps_r
    omega = 2.0 * np.pi * freq_op
    a = geom["raio_a"]
    E0 = geom["E0"]

    J_total = (sigma * E0) + 1j * (omega * eps * E0)
    r = np.sort(np.unique(np.append(
        np.linspace(0.0, r_max_fator * a, n_pts), a
    )))
    H_complexo = np.zeros_like(r, dtype=complex)

    mask_in = r <= a
    H_complexo[mask_in] = (r[mask_in] / 2.0) * J_total

    mask_out = r > a
    H_complexo[mask_out] = (J_total * (a ** 2)) / (2.0 * r[mask_out])
    return r, np.abs(H_complexo)


# ==============================================================================
# 4. VALIDACAO QUANTITATIVA
# ==============================================================================
pontos_validacao = [
    # (chave, label_freq, freq_Hz, tan_d_exp, independente)
    ("FR-4", "1 MHz", 1.0e6, 0.0140, True),
    ("FR-4", "100 MHz", 1.0e8, 0.0150, True),
    ("FR-4", "1 GHz", 1.0e9, 0.0160, False),
    ("FR-4", "10 GHz", 1.0e10, 0.0250, True),
    ("Baquelite", "60 Hz", 60.0, 0.0650, True),
    ("Baquelite", "1 kHz", 1.0e3, 0.0450, True),
    ("Baquelite", "1 MHz", 1.0e6, 0.0350, False),
    ("Baquelite", "100 MHz", 1.0e8, 0.0380, True),
    ("Agua_Destilada", "1 kHz", 1.0e3, 44.94, False),
    ("Agua_Destilada", "10 kHz", 1.0e4, 4.494, False),
    ("Agua_Destilada", "100 kHz", 1.0e5, 0.4494, False),
    ("Agua_Destilada", "1 GHz", 1.0e9, 0.0550, True),
]


def executar_validacao():
    """Calcula Modelo A, Modelo B, Erro Relativo e RMSE para a Tabela 3."""
    registros = []
    for chave, lbl_f, f_hz, y_exp, indep in pontos_validacao:
        props = materiais[chave]
        mod_a, _ = calcular_modelo_a(props["eps_r"], props["sigma"], f_hz)
        mod_b = calcular_modelo_b(chave, props, f_hz)
        erro_rel = abs(mod_b - y_exp) / abs(y_exp) * 100.0
        registros.append({
            "Material": props["nome"],
            "Frequencia": lbl_f,
            "Freq_Hz": f_hz,
            "Modelo_A": mod_a,
            "Modelo_B": mod_b,
            "Experimental": y_exp,
            "Erro_Rel_pct": erro_rel,
            "Independente": indep,
        })
    df_val = pd.DataFrame(registros)

    # Estatisticas globais (N = 12) e pontos independentes (N = 7)
    rmse_12 = np.sqrt(np.mean((df_val["Modelo_B"] - df_val["Experimental"]) ** 2))
    err_12 = df_val["Erro_Rel_pct"].mean()

    df_ind = df_val[df_val["Independente"]]
    rmse_7 = np.sqrt(np.mean((df_ind["Modelo_B"] - df_ind["Experimental"]) ** 2))
    err_7 = df_ind["Erro_Rel_pct"].mean()
    return df_val, (err_12, rmse_12), (err_7, rmse_7)


# ==============================================================================
# 5. ROTINAS DE POS-PROCESSAMENTO GRAFICO (>= 300 DPI)
# ==============================================================================
def gerar_figuras(df_val):
    """Gera e salva as Figuras 1, 2, 3 e 4 do relatorio em 300 dpi."""
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

    # --- FIGURA 1: Ondas Ic(t) e Id(t) em f = fc ---
    fig1, axes = plt.subplots(3, 1, figsize=(8, 8), constrained_layout=True)
    for ax, (chave, props) in zip(axes, materiais.items()):
        _, fc = calcular_modelo_a(props["eps_r"], props["sigma"], f_espectral)
        t, _, Ic_t, Id_t = simular_dominio_tempo(
            props["eps_r"], props["sigma"], geometria, freq_op=fc
        )
        ciclos = t * fc
        escala = 1e3 if chave == "Agua_Destilada" else 1e9
        unid = "mA" if chave == "Agua_Destilada" else "nA"
        fc_txt = f"{fc/1e3:.2f} kHz" if fc >= 1e3 else f"{fc:.2f} Hz"

        ax.plot(ciclos, Ic_t * escala, "r-", lw=2, label="Ic(t) - Conducao")
        ax.plot(ciclos, Id_t * escala, "b--", lw=2, label="Id(t) - Deslocamento")
        ax.set_title(f"{props['nome']} - Operacao em f = fc ({fc_txt})")
        ax.set_ylabel(f"Corrente ({unid})")
        ax.set_xlabel("Tempo normalizado t * f (ciclos)")
        ax.set_xlim(0, 2)
        ax.legend(loc="upper right")
    fig1.savefig("figura1_correntes_temporais.png", dpi=300)

    # --- FIGURA 2: Perfil radial de |H_phi(r)| a 1 MHz ---
    fig2, ax2 = plt.subplots(figsize=(8, 4.8), constrained_layout=True)
    for chave, props in materiais.items():
        r, H_mag = calcular_perfil_radial_H(
            props["eps_r"], props["sigma"], geometria, freq_op=1e6
        )
        H_mA = H_mag * 1e3
        ax2.plot(
            r * 1e3, H_mA, color=props["cor"], lw=2.2,
            label=f"{props['nome']} (|H|max = {np.max(H_mA):.2f} mA/m)"
        )
    ax2.axvline(20.0, color="k", ls=":", lw=1.3)
    ax2.set_xlabel("Distancia radial r (mm)")
    ax2.set_ylabel("Amplitude do Campo Magnetico |H_phi(r)| (mA/m)")
    ax2.set_xlim(0, 60)
    ax2.set_ylim(0, 300)
    ax2.legend(loc="upper right")
    fig2.savefig("figura2_perfil_radial_H.png", dpi=300)

    # --- FIGURA 3: Varredura espectral (1 Hz a 10 GHz) ---
    fig3, ax3 = plt.subplots(figsize=(8.2, 5), constrained_layout=True)
    for chave, props in materiais.items():
        mod_a, fc = calcular_modelo_a(props["eps_r"], props["sigma"], f_espectral)
        mod_b = calcular_modelo_b(chave, props, f_espectral)
        ax3.loglog(f_espectral, mod_a, color=props["cor"], lw=2,
                   label=f"{props['nome']}: Modelo A")
        ax3.loglog(f_espectral, mod_b, color=props["cor"], ls="--", lw=1.8,
                   label=f"{props['nome']}: Modelo B")
        ax3.plot(fc, 1.0, "o", color=props["cor"], ms=8, mfc="white", mew=2)
    ax3.axhline(1.0, color="k", ls=":", lw=1.2, label="Limiar (|Jc| = |Jd|)")
    ax3.set_xlabel("Frequencia f (Hz)")
    ax3.set_ylabel("Razao |Jc|/|Jd| e Tangente de Perdas tan delta (adim.)")
    ax3.set_xlim(1e0, 1e10)
    ax3.legend(loc="upper right", fontsize=8)
    fig3.savefig("figura3_varredura_espectral.png", dpi=300)

    # --- FIGURA 4: Validacao Modelos A e B vs. Pontos Experimentais ---
    fig4, axes4 = plt.subplots(1, 3, figsize=(11, 3.8), constrained_layout=True)
    for ax, (chave, props) in zip(axes4, materiais.items()):
        mod_a, _ = calcular_modelo_a(props["eps_r"], props["sigma"], f_espectral)
        mod_b = calcular_modelo_b(chave, props, f_espectral)
        sub = df_val[df_val["Material"] == props["nome"]]
        ax.loglog(f_espectral, mod_a, "r-", lw=1.8, label="Modelo A")
        ax.loglog(f_espectral, mod_b, "b--", lw=1.8, label="Modelo B")
        ax.loglog(sub["Freq_Hz"], sub["Experimental"], "ks", ms=6,
                  label="Datasheet / Lit.")
        ax.set_title(props["nome"])
        ax.set_xlabel("Frequencia f (Hz)")
        ax.set_ylabel("Tangente de Perdas (adim.)")
        ax.set_xlim(1e0, 1e10)
        ax.set_ylim(1e-10, 1e6)
        ax.legend(loc="lower left", fontsize=8)
    fig4.savefig("figura4_validacao_experimental.png", dpi=300)
    plt.close("all")


# ==============================================================================
# 6. EXECUCAO PRINCIPAL
# ==============================================================================
if __name__ == "__main__":
    print("=" * 72)
    print("RESULTADOS NUMERICOS DA SIMULACAO (GCET1024 - P3)")
    print("=" * 72)

    for chave, props in materiais.items():
        _, fc = calcular_modelo_a(props["eps_r"], props["sigma"], f_espectral)
        _, _, Ic_t, Id_t = simular_dominio_tempo(
            props["eps_r"], props["sigma"], geometria, freq_op=fc
        )
        _, H_mag = calcular_perfil_radial_H(
            props["eps_r"], props["sigma"], geometria, freq_op=1e6
        )
        print(f"\nMaterial: {props['nome']}")
        print(f"  -> Frequencia de transicao (fc): {fc:.4e} Hz")
        print(f"  -> Pico Ic = Id em f = fc:       {np.max(Ic_t):.4e} A")
        print(f"  -> Pico |H_phi(r=a)| a 1 MHz:    {np.max(H_mag)*1e3:.2f} mA/m")

    df_validacao, (err_12, rmse_12), (err_7, rmse_7) = executar_validacao()
    print("\n" + "=" * 72)
    print("VALIDACAO QUANTITATIVA (TABELA 3)")
    print("=" * 72)
    print(df_validacao.to_string(index=False))
    print(f"\nGlobal (N = 12):        Erro medio = {err_12:.2f}% | RMSE = {rmse_12:.4f}")
    print(f"Independentes (N = 7):  Erro medio = {err_7:.2f}% | RMSE = {rmse_7:.4f}")

    gerar_figuras(df_validacao)
    print("\n[OK] Figuras 1 a 4 geradas em 300 dpi com sucesso.")
