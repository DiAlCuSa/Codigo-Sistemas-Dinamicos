"""
sdutils: herramientas comunes para los notebooks de Sistemas Dinámicos.

Contiene:
- euler, rk4: integradores numéricos para sistemas dx/dt = f(t, x) de cualquier dimensión.
- iterar: iteración de mapas discretos x_{t+1} = f(x_t).
- clasificar_punto_fijo: clasificación de un punto fijo 2D a partir de su Jacobiano.
- campo_vectorial: dibuja el campo de direcciones (normalizado) de un sistema 2D.
- ceroclinas: dibuja las curvas dx/dt = 0 y dy/dt = 0 de un sistema 2D.
- trayectorias: integra y dibuja trayectorias en el plano fase.
- plano_traza_determinante: mapa de clasificación de puntos fijos 2D.
- telarana: diagrama de telaraña (cobweb) para mapas 1D.
"""

import numpy as np
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Integradores numéricos
# ---------------------------------------------------------------------------

def euler(f, x0, t):
    """Método de Euler explícito.

    f  : función f(t, x) que devuelve dx/dt (escalar o arreglo).
    x0 : condición inicial (escalar o arreglo).
    t  : arreglo de tiempos (t[0] es el tiempo inicial). El paso puede variar.

    Devuelve un arreglo con la solución en cada tiempo: forma (len(t),) o (len(t), dim).
    """
    t = np.asarray(t, dtype=float)
    x = np.zeros((len(t),) + np.shape(x0))
    x[0] = x0
    for i in range(len(t) - 1):
        h = t[i + 1] - t[i]
        x[i + 1] = x[i] + h * np.asarray(f(t[i], x[i]))
    return x


def rk4(f, x0, t):
    """Método de Runge-Kutta clásico de 4 etapas (orden 4).

    Mismos argumentos que `euler`.
    """
    t = np.asarray(t, dtype=float)
    x = np.zeros((len(t),) + np.shape(x0))
    x[0] = x0
    for i in range(len(t) - 1):
        h = t[i + 1] - t[i]
        ti, xi = t[i], x[i]
        k1 = np.asarray(f(ti, xi))
        k2 = np.asarray(f(ti + h / 2, xi + h / 2 * k1))
        k3 = np.asarray(f(ti + h / 2, xi + h / 2 * k2))
        k4 = np.asarray(f(ti + h, xi + h * k3))
        x[i + 1] = xi + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return x


# ---------------------------------------------------------------------------
# Mapas discretos
# ---------------------------------------------------------------------------

def iterar(f, x0, n):
    """Itera el mapa x_{t+1} = f(x_t) n veces. Devuelve [x_0, x_1, ..., x_n]."""
    x = np.zeros(n + 1)
    x[0] = x0
    for i in range(n):
        x[i + 1] = f(x[i])
    return x


def telarana(f, x0, n, ax=None, xmin=0.0, xmax=1.0):
    """Diagrama de telaraña (cobweb) de un mapa 1D en el intervalo [xmin, xmax]."""
    if ax is None:
        ax = plt.gca()
    xs = np.linspace(xmin, xmax, 500)
    ax.plot(xs, [f(v) for v in xs], 'C0', lw=2, label='$x_{t+1}=f(x_t)$')
    ax.plot(xs, xs, 'k--', lw=1, label='$x_{t+1}=x_t$')
    x = x0
    px, py = [x], [xmin]
    for _ in range(n):
        y = f(x)
        px += [x, y]
        py += [y, y]
        x = y
    ax.plot(px, py, 'C3', lw=0.8, alpha=0.8)
    ax.plot(x0, xmin, 'C3o')
    ax.set_xlim(xmin, xmax)
    ax.set_xlabel('$x_t$')
    ax.set_ylabel('$x_{t+1}$')
    return ax


# ---------------------------------------------------------------------------
# Análisis de estabilidad en 2D
# ---------------------------------------------------------------------------

def clasificar_punto_fijo(J, tol=1e-12):
    """Clasifica un punto fijo de un sistema 2D a partir de su matriz Jacobiana J.

    Usa la traza (tau), el determinante (Delta) y el discriminante tau^2 - 4 Delta:
      - Delta < 0                    -> punto silla (siempre inestable)
      - Delta > 0, tau^2 - 4Delta > 0 -> nodo (estable si tau < 0)
      - Delta > 0, tau^2 - 4Delta < 0 -> foco/espiral (estable si tau < 0); centro si tau = 0
      - Delta = 0                    -> caso degenerado (hay un valor propio cero)

    Devuelve un diccionario con traza, determinante, discriminante, valores propios y tipo.
    """
    J = np.asarray(J, dtype=float)
    tau = np.trace(J)
    delta = np.linalg.det(J)
    disc = tau ** 2 - 4 * delta
    vals = np.linalg.eigvals(J)

    if abs(delta) < tol:
        tipo = 'degenerado (un valor propio es cero)'
    elif delta < 0:
        tipo = 'punto silla (inestable)'
    elif abs(tau) < tol:
        tipo = 'centro (estabilidad neutra)'
    else:
        estab = 'estable' if tau < 0 else 'inestable'
        if abs(disc) < tol:
            tipo = f'nodo degenerado {estab}'
        elif disc > 0:
            tipo = f'nodo {estab}'
        else:
            tipo = f'foco (espiral) {estab}'

    return {'traza': tau, 'determinante': delta, 'discriminante': disc,
            'valores_propios': vals, 'tipo': tipo}


def imprimir_clasificacion(J, nombre='Punto fijo'):
    """Imprime de forma legible el resultado de `clasificar_punto_fijo`."""
    c = clasificar_punto_fijo(J)
    l1, l2 = c['valores_propios']
    print(f"{nombre}: {c['tipo']}")
    print(f"  traza = {c['traza']:.4g}, determinante = {c['determinante']:.4g}, "
          f"discriminante = {c['discriminante']:.4g}")
    print(f"  valores propios: {np.round(l1, 4)}, {np.round(l2, 4)}")
    return c


def campo_vectorial(f, xlim, ylim, n=20, ax=None, normalizar=True, **kwargs):
    """Dibuja el campo de direcciones de un sistema 2D autónomo.

    f(x, y) debe devolver (dx/dt, dy/dt) y aceptar arreglos de numpy.
    """
    if ax is None:
        ax = plt.gca()
    X, Y = np.meshgrid(np.linspace(*xlim, n), np.linspace(*ylim, n))
    U, V = f(X, Y)
    U = np.asarray(U, dtype=float) * np.ones_like(X)
    V = np.asarray(V, dtype=float) * np.ones_like(X)
    if normalizar:
        M = np.hypot(U, V)
        M[M == 0] = 1.0
        U, V = U / M, V / M
    kwargs.setdefault('color', 'gray')
    kwargs.setdefault('alpha', 0.6)
    ax.quiver(X, Y, U, V, **kwargs)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    return ax


def ceroclinas(f, xlim, ylim, ax=None, n=400, nombres=('$\\dot x = 0$', '$\\dot y = 0$')):
    """Dibuja las ceroclinas de un sistema 2D: las curvas donde dx/dt = 0 y dy/dt = 0.

    f(x, y) debe devolver (dx/dt, dy/dt) y aceptar arreglos. Funciona con cualquier
    forma de ceroclina (rectas verticales, curvas, varias ramas) porque usa curvas de nivel.
    """
    if ax is None:
        ax = plt.gca()
    X, Y = np.meshgrid(np.linspace(*xlim, n), np.linspace(*ylim, n))
    U, V = f(X, Y)
    U = np.asarray(U, dtype=float) * np.ones_like(X)
    V = np.asarray(V, dtype=float) * np.ones_like(X)
    ax.contour(X, Y, U, levels=[0], colors='C0', linewidths=2)
    ax.contour(X, Y, V, levels=[0], colors='C1', linewidths=2)
    ax.plot([], [], 'C0', lw=2, label=nombres[0])
    ax.plot([], [], 'C1', lw=2, label=nombres[1])
    return ax


def trayectorias(f, condiciones, t, ax=None, limite=None, **kwargs):
    """Integra con RK4 y dibuja trayectorias de un sistema 2D autónomo.

    f(x, y) devuelve (dx/dt, dy/dt); condiciones es una lista de puntos (x0, y0).
    Si se da `limite`, la trayectoria se corta cuando |x| o |y| lo superan
    (útil para sistemas inestables que crecen sin límite).
    """
    if ax is None:
        ax = plt.gca()
    g = lambda t_, s: np.array(f(s[0], s[1]), dtype=float)
    kwargs.setdefault('color', 'C3')
    kwargs.setdefault('lw', 1.2)
    sols = []
    with np.errstate(over='ignore', invalid='ignore'):
        for x0 in condiciones:
            sol = rk4(g, np.array(x0, dtype=float), t)
            if limite is not None:
                fuera = np.any(~np.isfinite(sol) | (np.abs(sol) > limite), axis=1)
                if fuera.any():
                    sol = sol[:np.argmax(fuera) + 1]
            ax.plot(sol[:, 0], sol[:, 1], **kwargs)
            ax.plot(sol[0, 0], sol[0, 1], 'o', color=kwargs['color'], ms=3)
            sols.append(sol)
    return sols


def plano_traza_determinante(ax=None, puntos=(), lim=(-6, 6)):
    """Dibuja el plano traza-determinante con las regiones de clasificación.

    puntos: lista de tuplas (traza, determinante, etiqueta) para marcar sistemas concretos.
    """
    if ax is None:
        ax = plt.gca()
    tau = np.linspace(*lim, 400)
    ax.plot(tau, tau**2 / 4, 'k', lw=1.5, label=r'$\Delta = \tau^2/4$')
    ax.axhline(0, color='k', lw=1.5)
    ax.plot([0, 0], [0, lim[1] ** 2 / 4], 'k--', lw=1)
    top = lim[1] ** 2 / 4
    ax.text(0, -top * 0.35, 'SILLAS', ha='center', fontsize=10)
    ax.text(-lim[1] * 0.25, top * 0.55, 'focos\nestables', ha='center', fontsize=9)
    ax.text(lim[1] * 0.25, top * 0.55, 'focos\ninestables', ha='center', fontsize=9)
    ax.text(-lim[1] * 0.8, top * 0.12, 'nodos\nestables', ha='center', fontsize=9)
    ax.text(lim[1] * 0.8, top * 0.12, 'nodos\ninestables', ha='center', fontsize=9)
    ax.text(0.15, top * 0.9, 'centros', fontsize=8, rotation=90, va='top')
    for i, (t_, d_, et) in enumerate(puntos):
        ax.plot(t_, d_, 'o', ms=9, color=f'C{i % 10}', mec='k', label=et)
    ax.set_xlim(*lim)
    ax.set_ylim(-top * 0.6, top)
    ax.set_xlabel(r'traza $\tau = \lambda_1 + \lambda_2$')
    ax.set_ylabel(r'determinante $\Delta = \lambda_1 \lambda_2$')
    return ax
