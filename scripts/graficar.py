import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

CSV_DIR = Path(__file__).resolve().parent.parent / "csv"

df_traj = pd.read_csv(CSV_DIR / "trayectoria.csv")
df_haz = pd.read_csv(CSV_DIR / "haz_salida.csv")

extraidas = df_haz[df_haz["extraida"] == 1]
perdidas = df_haz[df_haz["extraida"] == 0]

eficiencia = (len(extraidas) / len(df_haz)) * 100
energia_media = extraidas["energia_MeV"].mean() if len(extraidas) > 0 else 0
energia_std = extraidas["energia_MeV"].std() if len(extraidas) > 0 else 0

print(f"Eficiencia de extracción: {len(extraidas)}/{len(df_haz)} ({eficiencia:.4f}%)")
print(f"Energía cinética promedio: {energia_media:.4f} ± {energia_std:.4f} MeV")

fig, axes = plt.subplots(1, 3, figsize=(16, 5))
fig.suptitle("Simulación de Ciclotrón Universitario (Ø 35 cm | B0 = 1.011 T | V0 = 10 kV)", fontsize=14, fontweight="bold")

ax1 = axes[0]
theta = np.linspace(0, 2 * np.pi, 300)
ax1.plot(17.5 * np.cos(theta), 17.5 * np.sin(theta), "k--", linewidth=1.5, label="Límite cámara (17.5 cm)")
ax1.axvspan(-0.6, 0.6, color="gold", alpha=0.3, label="Rendija RF (1.2 cm)")
ax1.plot(df_traj["x"] * 100, df_traj["y"] * 100, color="royalblue", linewidth=0.8)

ax1.set_title("Trayectoria del Protón Testigo")
ax1.set_xlabel("x (cm)")
ax1.set_ylabel("y (cm)")
ax1.set_aspect("equal")
ax1.grid(True, linestyle=":", alpha=0.6)
ax1.legend(loc="upper right", fontsize=8)

ax2 = axes[1]
if len(extraidas) > 0:
    ax2.hist(extraidas["energia_MeV"], bins=25, color="seagreen", edgecolor="black", alpha=0.8)
    ax2.axvline(energia_media, color="red", linestyle="--", linewidth=1.5, label=f"Media: {energia_media:.3f} MeV")
ax2.set_title(f"Espectro de Energía ({eficiencia:.3f}% extraídos)")
ax2.set_xlabel("Energía Cinética (MeV)")
ax2.set_ylabel("Número de Protones")
ax2.grid(True, linestyle=":", alpha=0.6)
ax2.legend()

ax3 = axes[2]
ax3.scatter(perdidas["radio_m"] * 100, perdidas["z_m"] * 100, color="crimson", alpha=0.7, s=20, label="Perdidos / Atrapados")
ax3.scatter(extraidas["radio_m"] * 100, extraidas["z_m"] * 100, color="dodgerblue", alpha=0.7, s=15, label="Extraídos")
ax3.axvline(17.5, color="black", linestyle="--", linewidth=1.2, label="Radio extracción")

ax3.axhline(1.5, color="gray", linestyle=":", linewidth=1.2, label="Paredes Des (±1.5 cm)")
ax3.axhline(-1.5, color="gray", linestyle=":", linewidth=1.2)
ax3.set_ylim(-1.8, 1.8) # Enmarca mejor el interior de las Des

ax3.set_title("Distribución Espacial Final del Haz")
ax3.set_xlabel("Radio final r (cm)")
ax3.set_ylabel("Altura vertical z (cm)")
ax3.grid(True, linestyle=":", alpha=0.6)
ax3.legend(loc="lower left", fontsize=8)

plt.tight_layout()
plt.savefig("resultados_ciclotron.png", dpi=300)
plt.show()
