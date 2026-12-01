# Sistemas Dinámicos con Python

Notebooks de Jupyter para aprender **sistemas dinámicos** desde cero: qué son, cómo se analizan y cómo se simulan en la computadora. Cada notebook combina teoría explicada paso a paso, código comentado y **controles interactivos** (sliders) para experimentar con los parámetros.

Está pensado para estudiantes de licenciatura que ya conocen cálculo y algo de ecuaciones diferenciales.

[![Abrir en Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master)

---

## Contenido

1. [¿Qué es un sistema dinámico?](#qué-es-un-sistema-dinámico)
2. [Conceptos clave](#conceptos-clave)
3. [Ruta de aprendizaje (notebooks)](#ruta-de-aprendizaje)
4. [Cómo usar los notebooks](#cómo-usar-los-notebooks)
5. [Estructura del repositorio](#estructura-del-repositorio)
6. [Referencias](#referencias)

---

## ¿Qué es un sistema dinámico?

Un **sistema dinámico** es cualquier cosa que **cambia con el tiempo siguiendo una regla**. Tiene dos ingredientes:

* **Estado**: los números que describen al sistema en un instante. Puede ser la población de una especie, el voltaje de una neurona, la posición y velocidad de un péndulo, o la fracción de personas infectadas.
* **Regla de evolución**: cómo el estado actual determina el estado futuro.

La pregunta central no es "¿cuál es la fórmula de la solución?" (casi nunca existe), sino **"¿qué hace el sistema a largo plazo?"**: ¿se estabiliza?, ¿oscila?, ¿crece sin límite?, ¿se vuelve impredecible?, ¿cómo cambia la respuesta si movemos un parámetro?

### Dos tipos de tiempo

| | Tiempo **discreto** (mapas) | Tiempo **continuo** (flujos) |
|---|---|---|
| Regla | $x_{t+1} = f(x_t)$ | $\dfrac{dx}{dt} = f(x)$ |
| El tiempo avanza | a saltos: generaciones, años, iteraciones | de forma continua |
| Ejemplo | población de insectos por generación | voltaje de una membrana |
| Punto fijo estable si | $\lvert f'(x^*)\rvert < 1$ | $f'(x^*) < 0$ |
| Notebooks | 01, 02, 03 | 04 a 11, 13 (el 12 trata ambos) |

### ¿Por qué importa?

Las mismas herramientas sirven para fenómenos muy distintos: epidemias (modelo SIR), impulsos nerviosos (FitzHugh-Nagumo), poblaciones (mapa logístico), reacciones químicas, circuitos, clima... Aprender a analizar **un** modelo es aprender a analizar **muchos**.

---

## Conceptos clave

**Punto fijo (equilibrio).** Un estado que no cambia: $f(x^*) = x^*$ en mapas, o $f(x^*) = 0$ en flujos. Si el sistema empieza ahí, se queda ahí.

**Estabilidad.** ¿Qué pasa si empujamos un poco al sistema fuera del punto fijo? Si regresa, el punto es **estable**; si se aleja, es **inestable**. Se decide con la derivada (en 1D) o con los **valores propios del Jacobiano** (en 2D o más).

**Retrato fase.** En vez de graficar cada variable contra el tiempo, se grafica una variable contra otra. Las flechas del **campo vectorial** muestran hacia dónde se mueve el sistema desde cada punto, y las **ceroclinas** (curvas donde una de las derivadas vale cero) ayudan a localizar los puntos fijos.

<p align="center"><img src="figuras/telarana.png" width="95%"><br>
<em>Diagrama de telaraña del mapa logístico: el mismo modelo converge, oscila o se vuelve caótico según el parámetro R (notebook 02).</em></p>

**Linealización.** Cerca de un punto fijo, un sistema no lineal se comporta como su aproximación lineal, $\dot{\mathbf x} \approx J\,\mathbf x$. Los valores propios de $J$ clasifican el punto fijo como nodo, foco (espiral), punto silla o centro. En 2D basta con la traza $\tau$ y el determinante $\Delta$ de $J$:

| | Valores propios | Tipo |
|---|---|---|
| $\Delta < 0$ | reales, de signo opuesto | **silla** (siempre inestable) |
| $\Delta > 0,\ \tau^2 > 4\Delta$ | reales, del mismo signo | **nodo** (estable si $\tau < 0$) |
| $\Delta > 0,\ \tau^2 < 4\Delta$ | complejos | **foco** (estable si $\tau < 0$) |
| $\Delta > 0,\ \tau = 0$ | imaginarios puros | **centro** |

<p align="center"><img src="figuras/retratos_fase_2d.png" width="100%"><br>
<em>Retratos fase con campo vectorial (flechas), ceroclinas (azul y naranja) y trayectorias (rojo) para los cuatro tipos de punto fijo, en el modelo de Romeo y Julieta (notebook 08).</em></p>

**Ciclo límite.** Una órbita cerrada y aislada que atrae (o repele) a las trayectorias vecinas: el sistema oscila con una amplitud y un periodo propios, sin importar dónde empezó. Es el origen de ritmos biológicos como el latido del corazón o el disparo repetitivo de una neurona.

<p align="center"><img src="figuras/potencial_accion.png" width="100%"><br>
<em>Excitabilidad en FitzHugh-Nagumo: por debajo del umbral el voltaje regresa al reposo; por encima, la neurona dispara un potencial de acción completo (notebook 10).</em></p>

**Bifurcación.** Un cambio cualitativo en la dinámica cuando un parámetro cruza un valor crítico: aparecen o desaparecen puntos fijos, o cambian su estabilidad. Cerca de una bifurcación el sistema puede mostrar **histéresis**: su estado depende de su historia.

<p align="center">
<img src="figuras/histeresis.png" width="48%">
<img src="figuras/bifurcacion_fhn.png" width="48%"><br>
<em>Izquierda: histéresis en una bifurcación subcrítica, donde el sistema salta en valores distintos al subir y al bajar el parámetro (notebook 06). Derecha: bifurcación de Hopf en FitzHugh-Nagumo, donde al aumentar la corriente el reposo se desestabiliza y aparece un ciclo límite (notebook 10).</em></p>

**Caos.** Comportamiento aperiódico y acotado de un sistema **determinista**, con **sensibilidad exponencial a las condiciones iniciales**: dos estados casi idénticos terminan siendo completamente distintos. Se mide con el **exponente de Lyapunov**; si es positivo, el sistema es caótico.

<p align="center"><img src="figuras/bifurcacion_logistico.png" width="85%"><br>
<em>Ruta al caos por duplicación de periodo en el mapa logístico, y su exponente de Lyapunov (notebook 03).</em></p>

**Atractor extraño.** En sistemas continuos, el caos necesita al menos tres dimensiones (teorema de Poincaré-Bendixson). Las trayectorias quedan en un objeto de geometría **fractal**, el atractor extraño, que se forma al **estirar y doblar** repetidamente el espacio fase. Aparece en modelos tan simples como el de Rössler y en reacciones químicas reales, como la de Belousov-Zhabotinsky.

<p align="center"><img src="figuras/atractor_rossler.png" width="95%"><br>
<em>Atractor de Rössler: la trayectoria gira de forma irregular sin repetirse nunca (notebook 13).</em></p>

**Métodos numéricos.** Como casi nunca hay solución exacta, se aproxima con métodos como **Euler** (error $\sim h$) o **Runge-Kutta 4** (error $\sim h^4$), donde $h$ es el tamaño de paso.

---

## Ruta de aprendizaje

Los notebooks están numerados en el orden sugerido. Cada uno sigue la misma estructura: **objetivo → teoría → análisis → simulación → 🎛️ explora (widgets) → preguntas → resumen**.

### Parte 1 · Sistemas discretos

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 01 | [La sucesión de Fibonacci](01_Fibonacci.ipynb) | Ecuaciones en diferencias, forma matricial, valores propios, razón áurea | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/01_Fibonacci.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=01_Fibonacci.ipynb) |
| 02 | [El mapa logístico](02_MapaLogistico.ipynb) | Puntos fijos, estabilidad $\lvert f'\rvert<1$, linealización, diagrama de telaraña | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/02_MapaLogistico.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=02_MapaLogistico.ipynb) |
| 03 | [Caos](03_Caos.ipynb) | Duplicación de periodo, diagrama de bifurcación, exponente de Lyapunov | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/03_Caos.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=03_Caos.ipynb) |

### Parte 2 · Métodos numéricos

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 04 | [Euler y Runge-Kutta](04_RungeKutta.ipynb) | Deducción de los métodos, error y orden de convergencia | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/04_RungeKutta.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=04_RungeKutta.ipynb) |
| 05 | [La ecuación del cable](05_EcuacionCable.ipynb) | Atenuación en dendritas, problemas de valor inicial frente a problemas de frontera | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/05_EcuacionCable.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=05_EcuacionCable.ipynb) |

### Parte 3 · Sistemas continuos en 1D

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 06 | [Bifurcaciones en 1D](06_Bifurcaciones1D.ipynb) | Recta fase, silla-nodo, transcrítica, tridente, histéresis | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/06_Bifurcaciones1D.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=06_Bifurcaciones1D.ipynb) |

### Parte 4 · Sistemas lineales en 2D

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 07 | [Sistema lineal 2D](07_SistemaLineal2D.ipynb) | Ceroclinas, retrato fase, Jacobiano, clasificación traza-determinante | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/07_SistemaLineal2D.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=07_SistemaLineal2D.ipynb) |
| 08 | [Romeo y Julieta](08_RomeoYJulieta.ipynb) | Modelo de Strogatz del amor: nodos, focos, sillas y centros | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/08_RomeoYJulieta.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=08_RomeoYJulieta.ipynb) |

### Parte 5 · Sistemas no lineales en biología

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 09 | [Modelo SIR](09_ModeloSIR.ipynb) | Epidemias, número reproductivo $R_0$, umbral epidémico | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/09_ModeloSIR.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=09_ModeloSIR.ipynb) |
| 10 | [FitzHugh-Nagumo](10_FitzHughNagumo.ipynb) | Potenciales de acción, excitabilidad, ciclos límite | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/10_FitzHughNagumo.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=10_FitzHughNagumo.ipynb) |
| 11 | [Dinámica viral en 3D](11_DinamicaViral3D.ipynb) | Modelo célula-virus, superficies ceroclinas en 3D, número reproductivo básico | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/11_DinamicaViral3D.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=11_DinamicaViral3D.ipynb) |

### Parte 6 · Síntesis: bifurcaciones y caos

| # | Notebook | Qué aprendes | Abrir |
|---|---|---|---|
| 12 | [Catálogo de bifurcaciones](12_CatalogoBifurcaciones.ipynb) | Idea unificadora por valores propios; duplicación de periodo, Neimark-Sacker, Hopf super y subcrítica, silla-nodo de ciclos, SNIC, homoclínica | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/12_CatalogoBifurcaciones.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=12_CatalogoBifurcaciones.ipynb) |
| 13 | [Atractores extraños](13_AtractoresExtranos.ipynb) | Poincaré-Bendixson, estirar y doblar, sistema de Rössler, caos químico (Belousov-Zhabotinsky, Willamowski-Rössler), reconstrucción por retardos | [Colab](https://colab.research.google.com/github/DiAlCuSa/Codigo-Sistemas-Dinamicos/blob/master/13_AtractoresExtranos.ipynb) · [Binder](https://mybinder.org/v2/gh/DiAlCuSa/Codigo-Sistemas-Dinamicos/master?labpath=13_AtractoresExtranos.ipynb) |

---

## Cómo usar los notebooks

### Opción 1 · En el navegador, sin instalar nada

* **Google Colab**: haz clic en el enlace *Colab* de cualquier notebook. Necesitas una cuenta de Google. El notebook descarga solo el archivo auxiliar `sdutils.py`.
* **Binder**: haz clic en *Binder*. Tarda uno o dos minutos en preparar el entorno la primera vez.

Después, en el menú elige **Ejecutar todo** (*Run all*) para que aparezcan las gráficas y los controles interactivos.

> **Sobre los widgets.** Las secciones "🎛️ Explora" usan `ipywidgets`. Se ven y funcionan en Jupyter, Colab y Binder, pero **no en la vista previa de GitHub**, que solo muestra el contenido estático.

### Opción 2 · En tu computadora

```bash
git clone https://github.com/DiAlCuSa/Codigo-Sistemas-Dinamicos.git
cd Codigo-Sistemas-Dinamicos
python -m venv .venv
source .venv/bin/activate        # en Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

---

## Estructura del repositorio

```
├── 01_ … 13_*.ipynb   notebooks, en el orden de la ruta de aprendizaje
├── sdutils.py         funciones comunes: euler, rk4, iterar, telarana,
│                      clasificar_punto_fijo, campo_vectorial, ceroclinas,
│                      trayectorias, plano_traza_determinante
├── figuras/           imágenes usadas en este README
└── requirements.txt   librerías necesarias
```

`sdutils.py` reúne el código que se repetía entre notebooks. Por ejemplo, `clasificar_punto_fijo(J)` recibe un Jacobiano 2×2 y devuelve si el punto es nodo, foco, silla o centro, y si es estable.

---

## Referencias

* S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2.ª ed., Westview Press, 2015. El texto base para casi todos los temas.
* J. D. Murray, *Mathematical Biology I: An Introduction*, 3.ª ed., Springer, 2002. Modelos de poblaciones y epidemias.
* G. B. Ermentrout y D. H. Terman, *Mathematical Foundations of Neuroscience*, Springer, 2010. Ecuación del cable y FitzHugh-Nagumo.
* M. A. Nowak y R. M. May, *Virus Dynamics*, Oxford University Press, 2000. Modelo célula-virus.
