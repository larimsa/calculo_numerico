"""
Métodos numéricos para a Equação de Kepler:  f(E) = E - e*sin(E) - M = 0

Cada função retorna (E, iteracoes, historico), em que historico é a lista
de aproximações produzidas, usada nos gráficos de convergência.
"""
import math

TOL = 1e-12
MAX_IT = 1000


def f(E, e, M):
    return E - e * math.sin(E) - M


def df(E, e):
    return 1.0 - e * math.cos(E)


def d2f(E, e):
    return e * math.sin(E)


def bissecao(e, M, tol=TOL, max_it=MAX_IT):
    """Intervalo inicial [M - e, M + e], que sempre contém a raiz."""
    a, b = M - e, M + e
    fa = f(a, e, M)
    hist = []
    for k in range(1, max_it + 1):
        c = 0.5 * (a + b)
        fc = f(c, e, M)
        hist.append(c)
        if fc == 0.0 or 0.5 * (b - a) < tol:
            return c, k, hist
        if fa * fc < 0:
            b = c
        else:
            a, fa = c, fc
    return c, max_it, hist


def ponto_fixo(e, M, E0=None, tol=TOL, max_it=MAX_IT):
    """Iteração clássica de Kepler: E_{k+1} = M + e*sin(E_k)."""
    E = M if E0 is None else E0
    hist = []
    for k in range(1, max_it + 1):
        E_novo = M + e * math.sin(E)
        hist.append(E_novo)
        if abs(E_novo - E) < tol:
            return E_novo, k, hist
        E = E_novo
    return E, max_it, hist


def newton(e, M, E0=None, tol=TOL, max_it=MAX_IT):
    E = M if E0 is None else E0
    hist = []
    for k in range(1, max_it + 1):
        E_novo = E - f(E, e, M) / df(E, e)
        hist.append(E_novo)
        if abs(E_novo - E) < tol:
            return E_novo, k, hist
        E = E_novo
    return E, max_it, hist


def secante(e, M, E0=None, E1=None, tol=TOL, max_it=MAX_IT):
    x0 = M if E0 is None else E0
    x1 = M + e if E1 is None else E1
    f0, f1 = f(x0, e, M), f(x1, e, M)
    hist = []
    for k in range(1, max_it + 1):
        if f1 == f0:
            return x1, k, hist
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        hist.append(x2)
        if abs(x2 - x1) < tol:
            return x2, k, hist
        x0, f0 = x1, f1
        x1, f1 = x2, f(x2, e, M)
    return x1, max_it, hist


def halley(e, M, E0=None, tol=TOL, max_it=MAX_IT):
    E = M if E0 is None else E0
    hist = []
    for k in range(1, max_it + 1):
        F, F1, F2 = f(E, e, M), df(E, e), d2f(E, e)
        E_novo = E - 2 * F * F1 / (2 * F1 ** 2 - F * F2)
        hist.append(E_novo)
        if abs(E_novo - E) < tol:
            return E_novo, k, hist
        E = E_novo
    return E, max_it, hist


def referencia(e, M):
    """Solução de referência: bissecção até esgotar a precisão de ponto flutuante."""
    a, b = M - e, M + e
    fa = f(a, e, M)
    for _ in range(200):
        c = 0.5 * (a + b)
        if c == a or c == b:
            break
        fc = f(c, e, M)
        if fa * fc <= 0:
            b = c
        else:
            a, fa = c, fc
    return 0.5 * (a + b)


METODOS = {
    "Bissecção": bissecao,
    "Ponto fixo": ponto_fixo,
    "Newton-Raphson": newton,
    "Secante": secante,
    "Halley": halley,
}


# ---------------- Posição orbital ----------------
MU_TERRA = 398600.4418  # km^3/s^2


def posicao_orbital(a, e, t, tp=0.0, metodo=newton):
    """Retorna (x, y, r, nu, iteracoes) no plano orbital no instante t (s)."""
    n = math.sqrt(MU_TERRA / a ** 3)
    M = math.fmod(n * (t - tp), 2 * math.pi)
    E, it, _ = metodo(e, M)
    x = a * (math.cos(E) - e)
    y = a * math.sqrt(1 - e ** 2) * math.sin(E)
    r = a * (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2),
                        math.sqrt(1 - e) * math.cos(E / 2))
    return x, y, r, nu, it
