"""Executa todos os experimentos do relatório e gera figuras e tabelas."""
import json
import math
import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from kepler import METODOS, referencia, posicao_orbital, newton, MU_TERRA

AQUI = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(AQUI, "..", "figuras")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.size": 11, "figure.dpi": 150})
CORES = {"Bissecção": "#7f7f7f", "Ponto fixo": "#d62728", "Newton-Raphson": "#1f77b4",
         "Secante": "#2ca02c", "Halley": "#9467bd"}
res = {}

# ---------- Exp. 1: varredura em M para várias excentricidades ----------
EXCS = [0.0167, 0.1, 0.5, 0.74, 0.9, 0.99]
Ms = np.linspace(0, 2 * math.pi, 1001)[1:-1]
refs = {e: [referencia(e, M) for M in Ms] for e in EXCS}
tab1 = {}
for nome, met in METODOS.items():
    tab1[nome] = {}
    for e in EXCS:
        its, errs, falhas = [], [], 0
        for M, Er in zip(Ms, refs[e]):
            E, k, _ = met(e, M)
            its.append(k)
            erro = abs(E - Er)
            errs.append(erro)
            if k >= 1000 or not math.isfinite(E) or erro > 1e-8:
                falhas += 1
        tab1[nome][str(e)] = {"media": float(np.mean(its)), "max": int(np.max(its)),
                              "erro_max": float(np.max(errs)), "falhas": falhas}
res["varredura"] = tab1

# ---------- Exp. 2: histórico de convergência ----------
for e in (0.5, 0.9):
    M = 1.0
    Er = referencia(e, M)
    plt.figure(figsize=(6.2, 4))
    for nome, met in METODOS.items():
        _, _, hist = met(e, M)
        erros = [max(abs(x - Er), 1e-17) for x in hist][:60]
        plt.semilogy(range(1, len(erros) + 1), erros, "o-", ms=3, label=nome, color=CORES[nome])
    plt.xlabel("Iteração $k$")
    plt.ylabel(r"$|E_k - E^*|$ (rad)")
    plt.title(f"Convergência para $M = 1$ rad, $e = {e}$")
    plt.grid(True, which="both", alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, f"convergencia_e{str(e).replace('.', '')}.png"))
    plt.close()
    res[f"conv_e{e}"] = {nome: len(met(e, 1.0)[2]) for nome, met in METODOS.items()}

# ordem de convergência estimada (e=0.5, M=1)
Er = referencia(0.5, 1.0)
ordens = {}
for nome, met in METODOS.items():
    _, _, hist = met(0.5, 1.0)
    erros = [abs(x - Er) for x in hist]
    q = []
    for k in range(2, len(erros)):
        if erros[k] > 1e-14 and erros[k - 1] > 1e-14 and erros[k - 2] > 1e-14:
            q.append(math.log(erros[k] / erros[k - 1]) / math.log(erros[k - 1] / erros[k - 2]))
    ordens[nome] = q[-1] if q else None
res["ordem_estimada"] = ordens

# ---------- Exp. 3: iterações médias vs excentricidade ----------
es = np.linspace(0.0, 0.99, 34)
Ms_g = np.linspace(0, 2 * math.pi, 201)[1:-1]
plt.figure(figsize=(6.2, 4))
for nome, met in METODOS.items():
    medias = [np.mean([met(e, M)[1] for M in Ms_g]) for e in es]
    plt.semilogy(es, medias, "-", lw=2, label=nome, color=CORES[nome])
plt.xlabel("Excentricidade $e$")
plt.ylabel("Iterações médias")
plt.title("Custo médio em função da excentricidade")
plt.grid(True, which="both", alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig(os.path.join(FIG, "iteracoes_vs_excentricidade.png"))
plt.close()

# ---------- Exp. 4: chute inicial do Newton para e alto ----------
e = 0.99
Ms_c = np.linspace(0, 2 * math.pi, 2001)[1:-1]
chutes = {r"$E_0 = M$": lambda M: M,
          r"$E_0 = M + e\,\sin M$": lambda M: M + e * math.sin(M),
          r"$E_0 = \pi$": lambda M: math.pi}
plt.figure(figsize=(6.2, 4))
chute_res = {}
for rot, g in chutes.items():
    its = [newton(e, M, E0=g(M))[1] for M in Ms_c]
    plt.plot(Ms_c, its, lw=1.2, label=rot)
    chute_res[rot] = {"media": float(np.mean(its)), "max": int(np.max(its))}
plt.xlabel("Anomalia média $M$ (rad)")
plt.ylabel("Iterações (Newton)")
plt.title(r"Influência do chute inicial, $e = 0{,}99$")
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig(os.path.join(FIG, "chute_inicial_newton.png"))
plt.close()
res["chute_inicial"] = chute_res

# ---------- Exp. 5: tempo de execução ----------
rng = np.random.default_rng(42)
Ms_t = rng.uniform(0, 2 * math.pi, 20000)
tempos = {}
for e in (0.1, 0.74):
    tempos[str(e)] = {}
    for nome, met in METODOS.items():
        t0 = time.perf_counter()
        for M in Ms_t:
            met(e, M)
        dt = time.perf_counter() - t0
        tempos[str(e)][nome] = dt / len(Ms_t) * 1e6  # microssegundos por solução
res["tempo_us"] = tempos

# ---------- Exp. 6: aplicação — satélite em órbita Molniya ----------
a, e = 26600.0, 0.74
T = 2 * math.pi * math.sqrt(a ** 3 / MU_TERRA)
ts = np.linspace(0, T, 2000)
pos = np.array([posicao_orbital(a, e, t) for t in ts])
x, y, r = pos[:, 0], pos[:, 1], pos[:, 2]

# validação: integração numérica do problema de dois corpos
rp = a * (1 - e)
vp = math.sqrt(MU_TERRA * (1 + e) / rp)


def dois_corpos(t, s):
    rr = math.hypot(s[0], s[1])
    return [s[2], s[3], -MU_TERRA * s[0] / rr ** 3, -MU_TERRA * s[1] / rr ** 3]


sol = solve_ivp(dois_corpos, (0, T), [rp, 0, 0, vp], t_eval=ts, rtol=1e-12, atol=1e-9, method="DOP853")
dif = np.hypot(sol.y[0] - x, sol.y[1] - y)
res["molniya"] = {"periodo_h": T / 3600, "r_perigeu_km": float(r.min()), "r_apogeu_km": float(r.max()),
                  "dif_max_km": float(dif.max()), "dif_max_m": float(dif.max() * 1000),
                  "iter_media_newton": float(pos[:, 4].mean()), "iter_max_newton": int(pos[:, 4].max())}

# fração do período passada no hemisfério do apogeu (x < 0)
res["molniya"]["frac_tempo_x_neg"] = float(np.mean(x < 0))

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
ax[0].plot(x / 1000, y / 1000, color="#1f77b4", lw=1.5)
ax[0].add_patch(plt.Circle((0, 0), 6.378, color="#2ca02c", alpha=0.6))
idx = np.linspace(0, len(ts) - 1, 25).astype(int)
ax[0].plot(x[idx] / 1000, y[idx] / 1000, "ko", ms=3)
ax[0].set_aspect("equal")
ax[0].set_xlabel("$x$ (10$^3$ km)")
ax[0].set_ylabel("$y$ (10$^3$ km)")
ax[0].set_title("Órbita Molniya (pontos a cada $T/24$)")
ax[0].grid(alpha=0.3)
ax[1].plot(ts / 3600, r / 1000, color="#d62728", lw=1.5)
ax[1].set_xlabel("Tempo desde o perigeu (h)")
ax[1].set_ylabel("Raio orbital $r$ (10$^3$ km)")
ax[1].set_title("Distância ao centro da Terra")
ax[1].grid(alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(FIG, "orbita_molniya.png"))
plt.close()

with open(os.path.join(AQUI, "resultados.json"), "w", encoding="utf-8") as fh:
    json.dump(res, fh, indent=2, ensure_ascii=False)
print(json.dumps(res, indent=2, ensure_ascii=False))
