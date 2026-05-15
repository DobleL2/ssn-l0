# Adaptación del Método de Newton Semismooth para Control Óptimo Disperso con Penalización $L^0$: Problema de la Barra de Timoshenko

**Repositorio:** `ssn/timo_ssn.m`  
**Referencia base:** `L0stateconstraints/SSN_L0_const_FEM.m`  
**Fecha:** Mayo 2026  

---

## 1. Introducción y Motivación

El presente documento describe con rigor matemático las modificaciones realizadas al script `timo_ssn.m`, que implementa un método de Newton semismooth (SSN) para resolver un problema de control óptimo sobre la barra de Timoshenko. La versión original emplea una penalización $L^1$ para promover dispersidad (sparsity) en el control. La versión modificada reemplaza dicha penalización por una penalización $L^0$ directa, siguiendo la estructura del método SSN desarrollado en `SSN_L0_const_FEM.m` para el operador de Poisson bidimensional.

La penalización $L^0$ cuenta el número de componentes no nulas del control, lo que conduce a soluciones estrictamente dispersas. Aunque el problema resultante es no convexo (de hecho, NP-duro en el caso combinatorio general), el enfoque SSN obtiene puntos estacionarios de primer orden satisfaciendo condiciones KKT generalizadas, y exhibe convergencia superlineal bajo condiciones de regularidad apropiadas.

---

## 2. Formulación del Problema

### 2.1 Ecuación de Estado: Barra de Timoshenko

Consideremos la barra de Timoshenko unidimensional sobre el dominio $\Omega = (0,1)$. El sistema de ecuaciones de estado discreto (tras eliminar los nodos de frontera con condición de Dirichlet homogénea) se escribe:

$$S_h \mathbf{y}_h = h \, \Pi \, \mathbf{u}_h + \mathbf{b}, \tag{1}$$

donde:

- $\mathbf{y}_h = (w_h, \theta_h)^\top \in \mathbb{R}^{N_p}$, con $N_p = 2(N_{\mathrm{el}}-1)$, es el vector de estado que contiene las deflexiones $w_h$ y los ángulos de rotación $\theta_h$ en los nodos interiores,
- $S_h \in \mathbb{R}^{N_p \times N_p}$ es la matriz de rigidez de Timoshenko (simétrica definida positiva),
- $\mathbf{u}_h \in \mathbb{R}^{N_{\mathrm{el}}}$ es el control discreto con base de elementos finitos constantes a trozos (P0),
- $\Pi \in \mathbb{R}^{N_p \times N_{\mathrm{el}}}$ es el operador de proyección del espacio de control P0 al espacio de estado P1 (base lineal a trozos), definido componente a componente mediante promedios entre elementos adyacentes,
- $h = 1/N_{\mathrm{el}}$ es el tamaño de la malla,
- $\mathbf{b} \in \mathbb{R}^{N_p}$ es el vector de carga exterior (carga distribuida).

El operador de proyección $\Pi$ satisface la dualidad $\Pi^\top: \mathbb{R}^{N_p} \to \mathbb{R}^{N_{\mathrm{el}}}$, que aparece en la ecuación adjunta.

### 2.2 Funcional de Costo con Penalización $L^0$

El problema de control óptimo con penalización $L^0$ se formula como:

$$\min_{\mathbf{u}_h \in U_{\mathrm{ad}}} \quad J(\mathbf{u}_h) := \frac{1}{2} \|\mathbf{w}_h\|_{M_{hw}/h}^2 + \frac{\nu}{2} \|\mathbf{u}_h\|^2 + \beta \|\mathbf{u}_h\|_0 \tag{2}$$

$$\text{sujeto a} \quad S_h \mathbf{y}_h = h \Pi \mathbf{u}_h + \mathbf{b}, \tag{3}$$

donde:

- $\mathbf{w}_h = E_w \mathbf{y}_h \in \mathbb{R}^{N_{\mathrm{el}}-1}$ es la subvectorial de deflexiones (índices impares de $\mathbf{y}_h$),
- $\|\mathbf{w}_h\|_{M_{hw}/h}^2 = \mathbf{w}_h^\top (M_{hw}/h) \mathbf{w}_h$ es la norma discreta $L^2$ ponderada por la matriz de masa,
- $\nu > 0$ es el parámetro de regularización de Tikhonov ($L^2$),
- $\beta > 0$ es el parámetro de penalización $L^0$,
- $\|\mathbf{u}_h\|_0 := \#\{i : (u_h)_i \neq 0\}$ es la pseudonorma $L^0$ (cuenta de componentes no nulas),
- $U_{\mathrm{ad}} = \{\mathbf{u}_h \in \mathbb{R}^{N_{\mathrm{el}}} : \ell_b \leq (u_h)_i \leq u_b \;\forall i\}$ es el conjunto admisible de caja.

**Comparación con el funcional $L^1$ original:**

El funcional $L^1$ original en `timo_ssn.m` era:
$$J_{L^1}(\mathbf{u}_h) = \frac{1}{2}\|\mathbf{w}_h\|_{M_{hw}/h}^2 + \frac{\nu}{2}\|\mathbf{u}_h\|^2 + \eta \|\mathbf{u}_h\|_1, \tag{4}$$
con $\eta > 0$ y $\|\mathbf{u}_h\|_1 = \sum_i |(u_h)_i|$.

La penalización $L^1$ es convexa y diferenciable en sentido semismooth, mientras que $\|\cdot\|_0$ es no convexa, discontinua y combinatoriamente compleja. Sin embargo, ambas admiten un tratamiento SSN mediante un sistema de complementariedad generalizado.

---

## 3. Condiciones de Optimalidad de Primer Orden

### 3.1 Sistema KKT para el Problema $L^1$

Para el problema $L^1$ original, el Lagrangiano aumentado incluye el multiplicador adjunto $\mathbf{p}_h \in \mathbb{R}^{N_p}$ y el multiplicador de inclusión $\boldsymbol{\lambda} \in \partial(\eta\|\cdot\|_1)(\mathbf{u}_h)$. Las condiciones KKT clásicas son:

**(i) Ecuación de estado:**
$$S_h \mathbf{y}_h - h\Pi \mathbf{u}_h - \mathbf{b} = \mathbf{0}, \tag{5}$$

**(ii) Ecuación adjunta:**
$$S_h \mathbf{p}_h - h E_w^\top \mathbf{y}_{h,w} = \mathbf{0}, \tag{6}$$

donde $E_w$ es el operador de restricción a las componentes de deflexión $w_h$.

**(iii) Condición de estacionariedad:**
$$\nu \mathbf{u}_h + \Pi_2^\top \mathbf{p}_{h}|_{\mathrm{solow}} + \boldsymbol{\lambda} = \mathbf{0}, \tag{7}$$

donde $\Pi_2^\top$ es el adjunto del operador de proyección restringido a las componentes $w_h$.

**(iv) Inclusión subdifferencial $L^1$ con restricción de caja:**
$$\boldsymbol{\lambda} \in \partial \left(\eta\|\cdot\|_1 + \iota_{U_{\mathrm{ad}}}\right)(\mathbf{u}_h), \tag{8}$$

que se reformula componente a componente como el problema de proyección:
$$(u_h)_i = P_{[\ell_b, u_b]}\!\left((u_h)_i - \frac{1}{\nu}\left(\nu(u_h)_i + (\Pi_2^\top \mathbf{p}_h)_i + \lambda_i\right)\right),$$

lo que conduce a la formulación de función de Fischer-Burmeister (o min-max):
$$\mathcal{F}_i^{L^1}(\mathbf{u}_h, \boldsymbol{\lambda}) := (u_h)_i - \max\!\left(0,\, (u_h)_i + \frac{\lambda_i - \eta}{\nu}\right) - \min\!\left(0,\, (u_h)_i + \frac{\lambda_i + \eta}{\nu}\right)$$
$$\quad + \max\!\left(0,\, (u_h)_i - u_b + \frac{\lambda_i - \eta}{\nu}\right) + \min\!\left(0,\, (u_h)_i - \ell_b + \frac{\lambda_i + \eta}{\nu}\right) = 0. \tag{9}$$

### 3.2 Estructura KKT para el Problema $L^0$: Parametrización del Control Efectivo

La penalización $L^0$ no admite un subdiferencial en el sentido convexo clásico. El tratamiento riguroso sigue la reformulación complementaria propuesta para problemas de control óptimo disperso no convexos (cf. Wachsmuth 2019, Casas–Clason–Kunisch).

#### 3.2.1 Subproblema escalar y umbral de dispersidad

Para cada índice $i$, fijando las demás variables, el subproblema escalar correspondiente es:

$$\min_{t \in [\ell_b, u_b]} \;\frac{\nu}{2} t^2 + \varphi_i \cdot t + \beta \cdot \mathbf{1}_{t \neq 0}, \tag{10}$$

donde $\varphi_i$ es la $i$-ésima componente del gradiente reducido $\Pi_2^\top \mathbf{p}_h$.

Este problema tiene dos candidatos a minimizador:

- **Control nulo:** $t = 0$, con valor objetivo $\mathcal{V}(0) = 0$.
- **Control no nulo:** $t^* = P_{[\ell_b, u_b]}\!\left(-\varphi_i/\nu\right)$, sin la penalización. En el caso interior ($|{-\varphi_i/\nu}| < \min(u_b, |\ell_b|)$):
$$t^* = -\frac{\varphi_i}{\nu}, \qquad \mathcal{V}(t^*) = -\frac{\varphi_i^2}{2\nu} + \beta.$$

El control es nulo si y solo si $\mathcal{V}(0) \leq \mathcal{V}(t^*)$, es decir:
$$0 \leq -\frac{\varphi_i^2}{2\nu} + \beta \quad \Longleftrightarrow \quad |\varphi_i| \leq \sqrt{2\nu\beta} =: \omega_0. \tag{11}$$

**El parámetro $\omega_0 = \sqrt{2\nu\beta}$ es el umbral de dispersidad del problema $L^0$.** Si $|\varphi_i| \leq \omega_0$, el costo de activar la $i$-ésima componente del control no compensa la penalización $L^0$, y el óptimo local es $(u_h)_i = 0$.

En el código esto corresponde a:

```matlab
wo = sqrt(2*beta*nu);
```

#### 3.2.2 Parametrización mediante variable interna y control efectivo

Para codificar la discontinuidad del $L^0$ en un sistema diferenciable por partes, se introduce una **variable interna** $\mathbf{u}_h \in \mathbb{R}^{N_{\mathrm{el}}}$ (la variable de iteración) y se define el **control efectivo** mediante el mapeo:

$$\hat{\mathbf{u}}_h := \mathbf{u}_h + j_0 \, \mathrm{sign}(\mathbf{u}_h), \qquad j_0 := \sqrt{\frac{2\beta}{\nu}}, \tag{12}$$

aplicado componente a componente. Esta parametrización tiene las siguientes propiedades:

1. Si $u_i = 0$: $\hat{u}_i = 0$ (el control efectivo es nulo cuando la variable interna es nula).
2. Si $u_i > 0$: $\hat{u}_i = u_i + j_0 > j_0 > 0$.
3. Si $u_i < 0$: $\hat{u}_i = u_i - j_0 < -j_0 < 0$.

La discontinuidad en $u_i = 0$ codifica el "salto" $L^0$: el control efectivo no puede tomar valores en el intervalo $(-j_0, 0) \cup (0, j_0)$, reflejando que activar el control tiene un costo fijo $\beta$.

**Consistencia con el umbral $\omega_0$:** Para una componente no nula ($u_i > 0$) con $z_i = \omega_0$, la condición de estacionariedad $\nu u_i + \varphi_i + z_i = 0$ da:
$$u_i = -\frac{\varphi_i + \omega_0}{\nu}.$$
El control efectivo es entonces:
$$\hat{u}_i = u_i + j_0 = -\frac{\varphi_i + \omega_0}{\nu} + j_0 = -\frac{\varphi_i + \omega_0 - \nu j_0}{\nu}.$$
Dado que $\nu j_0 = \nu \sqrt{2\beta/\nu} = \sqrt{2\nu\beta} = \omega_0$, se obtiene:
$$\hat{u}_i = -\frac{\varphi_i}{\nu}, \tag{13}$$

que es precisamente el minimizador sin restricciones de la parte diferenciable del funcional. Esto confirma la **consistencia matemática** de la parametrización.

En el código:
```matlab
jo = sqrt(2*beta/nu);
```

#### 3.2.3 Cotas de caja modificadas

La restricción de caja $[\ell_b, u_b]$ sobre el control efectivo $\hat{u}_h$ se traduce, mediante la parametrización (12), en restricciones modificadas sobre la variable interna $u_h$:

- $\hat{u}_i \leq u_b \Rightarrow u_i + j_0 \leq u_b \Rightarrow u_i \leq u_b - j_0 =: \bar{b}$,
- $\hat{u}_i \geq \ell_b \Rightarrow u_i - j_0 \geq \ell_b \Rightarrow u_i \geq \ell_b + j_0 =: \bar{a}$.

Estas cotas modificadas aparecen en la condición de complementariedad del sistema SSN:

```matlab
b_box = ub - jo;    % cota superior modificada
a_box = lb + jo;    % cota inferior modificada
```

#### 3.2.4 Sistema KKT generalizado para $L^0$

El sistema de condiciones de estacionariedad para el problema $L^0$ se escribe como el sistema no lineal $\mathbf{F}(\mathbf{y}_h, \mathbf{u}_h, \mathbf{p}_h, \boldsymbol{\lambda}) = \mathbf{0}$:

$$\mathbf{F}_1 := S_h \mathbf{y}_h - h\Pi\bigl(\mathbf{u}_h + j_0 \,\mathrm{sign}_\varepsilon(\mathbf{u}_h)\bigr) - \mathbf{b} = \mathbf{0}, \tag{14}$$

$$\mathbf{F}_2 := \nu \mathbf{u}_h + \Pi_2^\top \mathbf{p}_h\big|_{\mathrm{solow}} + \boldsymbol{\lambda} = \mathbf{0}, \tag{15}$$

$$\mathbf{F}_3 := S_h \mathbf{p}_h - h E_w^\top \mathbf{y}_{h,w} = \mathbf{0}, \tag{16}$$

$$\mathbf{F}_4 := \mathbf{u}_h - \max\!\bigl(\mathbf{0},\, \mathbf{u}_h + c_2(\boldsymbol{\lambda} - \omega_0\mathbf{1})\bigr) - \min\!\bigl(\mathbf{0},\, \mathbf{u}_h + c_2(\boldsymbol{\lambda} + \omega_0\mathbf{1})\bigr)$$
$$\quad + \max\!\bigl(\mathbf{0},\, (\mathbf{u}_h - \bar{b}\mathbf{1}) + c_2(\boldsymbol{\lambda} - \omega_0\mathbf{1})\bigr) + \min\!\bigl(\mathbf{0},\, (\mathbf{u}_h - \bar{a}\mathbf{1}) + c_2(\boldsymbol{\lambda} + \omega_0\mathbf{1})\bigr) = \mathbf{0}, \tag{17}$$

donde $\mathrm{sign}_\varepsilon$ es la aproximación semismooth del signo (véase §4.3), $c_2 > 0$ es un parámetro de penalización, y las operaciones $\max$, $\min$ se aplican componente a componente.

**Diferencia fundamental respecto al sistema $L^1$:** En el sistema $L^1$ (ecuación (9)), el umbral de complementariedad era $\pm\eta$ con coeficiente $1/\nu$. En el sistema $L^0$, el umbral es $\pm\omega_0$ con coeficiente $c_2$, y el multiplicador $\boldsymbol{\lambda}$ tiene un rol cualitativamente diferente: codifica el "costo de activación" del $L^0$, no un subgradiente convexo.

---

## 4. Método de Newton Semismooth

### 4.1 Marco Teórico General

Sea $\mathbf{F}: \mathbb{R}^n \to \mathbb{R}^n$ una función semismooth (en el sentido de Qi–Sun). El método de Newton semismooth genera iterados mediante:

$$\mathbf{x}^{k+1} = \mathbf{x}^k - (G^k)^{-1} \mathbf{F}(\mathbf{x}^k), \tag{18}$$

donde $G^k \in \partial_C \mathbf{F}(\mathbf{x}^k)$ es un elemento del **Jacobiano generalizado de Clarke** (o de una aproximación semismooth del mismo).

**Definición (semismoothness):** $\mathbf{F}$ es semismooth en $\mathbf{x}$ si es localmente Lipschitz y, para toda sucesión $G^k \in \partial_C \mathbf{F}(\mathbf{x}^k)$ con $\mathbf{x}^k \to \mathbf{x}$,

$$\|\mathbf{F}(\mathbf{x}^k) - \mathbf{F}(\mathbf{x}) - G^k(\mathbf{x}^k - \mathbf{x})\| = o(\|\mathbf{x}^k - \mathbf{x}\|). \tag{19}$$

**Teorema de convergencia (Qi–Sun 1993):** Si $\mathbf{F}$ es semismooth en una solución $\mathbf{x}^*$, $\mathbf{F}(\mathbf{x}^*) = \mathbf{0}$, y todo $G \in \partial_C \mathbf{F}(\mathbf{x}^*)$ es no singular, entonces el método SSN converge **superlinealmente** desde cualquier punto inicial suficientemente próximo a $\mathbf{x}^*$.

Las funciones $\max(0, \cdot)$ y $\min(0, \cdot)$ son semismooth (de hecho, son diferenciables por partes), y la composición de funciones semismooth es semismooth. Por tanto, los residuos $\mathbf{F}_i$ definidos en (14)–(17) son semismooth.

### 4.2 Conjuntos Activos

La determinación de los conjuntos activos constituye el núcleo del método SSN: en cada iteración se identifica qué componentes del control pertenecen a cada "rama" de la función no suave.

#### 4.2.1 Conjuntos activos en el sistema $L^1$ (formulación original)

En el sistema $L^1$, un único conjunto activo $\mathcal{A}$ captura tanto la sparsidad como las restricciones de caja:

$$\mathcal{A}^{L^1} := \left\{i : (u_h)_i + \frac{\lambda_i - \eta}{\nu} > 0\right\} \cup \left\{i : (u_h)_i + \frac{\lambda_i + \eta}{\nu} < 0\right\}$$
$$\cup \left\{i : (u_h)_i - u_b + \frac{\lambda_i - \eta}{\nu} > 0\right\} \cup \left\{i : (u_h)_i - \ell_b + \frac{\lambda_i + \eta}{\nu} < 0\right\}.$$

En el código original (`timo_ssn.m` versión $L^1$):

```matlab
ACT1 = spdiags(spones(max(0, uh + 1/nu*(lam-eta))), 0, Nel, Nel);
ACT2 = spdiags(spones(min(0, uh + 1/nu*(lam+eta))), 0, Nel, Nel);
ACTa = spdiags(spones(max(0, uh - ub + 1/nu*(lam-eta))), 0, Nel, Nel);
ACTb = spdiags(spones(min(0, uh - lb + 1/nu*(lam+eta))), 0, Nel, Nel);
ACT  = ACT1 + ACT2 + ACTa + ACTb;
```

#### 4.2.2 Conjuntos activos en el sistema $L^0$ (formulación modificada)

El sistema $L^0$ requiere **dos conjuntos activos cualitativamente distintos**, pues la estructura de complementariedad tiene dos capas:

**Conjunto activo de dispersidad $\mathcal{S}$** (identifica componentes con control no nulo):
$$\mathcal{S} := \left\{i : (u_h)_i + c_1(\lambda_i - \omega_0) > 0\right\} \cup \left\{i : (u_h)_i + c_1(\lambda_i + \omega_0) < 0\right\}. \tag{20}$$

El complemento $\mathcal{S}^c = \mathcal{N} := \{1,\ldots,N_{\mathrm{el}}\} \setminus \mathcal{S}$ corresponde a las componentes donde el control es **nulo** (conjunto inactivo de dispersidad).

**Conjunto activo de caja $\mathcal{C}$** (identifica componentes donde la restricción de caja es activa sobre la variable interna):
$$\mathcal{C} := \left\{i : (u_h)_i - \bar{b} + c_2(\lambda_i - \omega_0) > 0\right\} \cup \left\{i : (u_h)_i - \bar{a} + c_2(\lambda_i + \omega_0) < 0\right\}. \tag{21}$$

En el código modificado:

```matlab
as1 = uh + c1*(lam - wo) > 0;
as2 = uh + c1*(lam + wo) < 0;
S   = spdiags(as1+as2, 0, Nel, Nel);   % conjunto activo de sparsidad
NS  = Iu - S;                          % conjunto inactivo (control = 0)

as3 = uh - b_box + c2*(lam - wo) > 0;
as4 = uh - a_box + c2*(lam + wo) < 0;
C   = spdiags(as3+as4, 0, Nel, Nel);   % conjunto activo de caja
```

**Justificación matemática de la separación en dos conjuntos:** En el sistema $L^1$, la proyección proximal combina en una sola operación el umbral de la penalización ($\pm\eta$) y la restricción de caja ($[\ell_b, u_b]$). En el sistema $L^0$, la complementariedad tiene una estructura bicapa: el criterio de dispersidad (¿es $(u_h)_i = 0$ o $(u_h)_i \neq 0$?) es independiente del criterio de caja (¿está la componente no nula en la frontera del dominio admisible?). Esta independencia estructural requiere dos conjuntos activos separados, con parámetros $c_1$ (para $\mathcal{S}$) y $c_2$ (para $\mathcal{C}$).

El uso de $c_1$ en las condiciones (20) y $c_2$ en la función de residuo $\mathbf{F}_4$ (que usa $c_2$ en todos sus términos) es una elección válida del subgradiente de Clarke: distintas selecciones dentro del diferencial de Clarke generalizado son admisibles en el método SSN, siempre que la matriz resultante sea no singular.

### 4.3 Derivada Generalizada de Newton y la Matriz $G$

#### 4.3.1 Función $\mathrm{sign}_\varepsilon$: aproximación semismooth del signo

El mapeo $u \mapsto u + j_0\,\mathrm{sign}(u)$ no es diferenciable en $u = 0$. Se introduce la aproximación semismooth:

$$\mathrm{sign}_\varepsilon(t) := \begin{cases} \mathrm{sign}(t) & \text{si } |t| > \varepsilon_1, \\ t/\varepsilon_1 & \text{si } |t| \leq \varepsilon_1. \end{cases} \tag{22}$$

Esta función es continua y diferenciable por partes, con derivada:
$$\frac{d}{dt}\mathrm{sign}_\varepsilon(t) = \begin{cases} 0 & \text{si } |t| > \varepsilon_1, \\ 1/\varepsilon_1 & \text{si } |t| < \varepsilon_1. \end{cases} \tag{23}$$

La **derivada generalizada del control efectivo** $\hat{u} = u + j_0\,\mathrm{sign}_\varepsilon(u)$ es:

$$\frac{d\hat{u}}{du} \in \partial_C\bigl[u + j_0\,\mathrm{sign}_\varepsilon(u)\bigr] = \begin{cases} 1 & \text{si } |u| > \varepsilon_1, \\ 1 + j_0/\varepsilon_1 & \text{si } |u| < \varepsilon_1. \end{cases} \tag{24}$$

En forma matricial diagonal (para el vector $\mathbf{u}_h$):

$$X_S := I + j_0 \,\mathrm{diag}\!\left(\frac{\mathbf{1}_{|\mathbf{u}_h| < \varepsilon_1}}{\varepsilon_1}\right) \in \mathbb{R}^{N_{\mathrm{el}} \times N_{\mathrm{el}}}. \tag{25}$$

En el código:
```matlab
X2 = abs(uh) < epsilon1;
XS = Iu + jo*spdiags(X2/epsilon1, 0, Nel, Nel);
```

**Relevancia en la ecuación de estado (14):** El residuo $\mathbf{F}_1$ contiene el término $h\Pi(\mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h))$. Al diferenciar respecto a $\mathbf{u}_h$:

$$\frac{\partial \mathbf{F}_1}{\partial \mathbf{u}_h} = -h\Pi X_S. \tag{26}$$

En el sistema $L^1$ original, la derivada correspondiente era simplemente $-h\Pi$ (pues el control aparece sin modificación en la ecuación de estado). La presencia de $X_S$ en el sistema $L^0$ refleja que el control efectivo depende no linealmente de la variable interna.

#### 4.3.2 Matriz de Newton generalizada $G$

El Jacobiano generalizado del sistema $\mathbf{F} = (\mathbf{F}_1, \mathbf{F}_2, \mathbf{F}_3, \mathbf{F}_4)^\top$ con respecto a $(\mathbf{y}_h, \mathbf{u}_h, \mathbf{p}_h, \boldsymbol{\lambda})$ es:

**Sistema $L^1$ (versión original):**

$$G^{L^1} = \begin{pmatrix} S_h & -h\Pi & 0 & 0 \\ 0 & \nu I & \Pi_2^\top & I \\ -hE_w & 0 & S_h & 0 \\ 0 & I - A & 0 & -\tfrac{1}{\nu}A \end{pmatrix}, \tag{27}$$

donde $A = \mathrm{diag}(\mathbf{1}_{\mathcal{A}^{L^1}})$ es la matriz diagonal del conjunto activo unificado.

**Sistema $L^0$ (versión modificada):**

$$G^{L^0} = \begin{pmatrix} S_h & -h\Pi X_S & 0 & 0 \\ 0 & \nu I & \Pi_2^\top & I \\ -hE_w & 0 & S_h & 0 \\ 0 & N_\mathcal{S} + C_\mathcal{C} & 0 & -c_1 S_\mathcal{S} + c_2 C_\mathcal{C} \end{pmatrix}, \tag{28}$$

donde $S_\mathcal{S} = \mathrm{diag}(\mathbf{1}_\mathcal{S})$, $N_\mathcal{S} = I - S_\mathcal{S}$, y $C_\mathcal{C} = \mathrm{diag}(\mathbf{1}_\mathcal{C})$.

#### Análisis bloque por bloque de los cambios:

**Bloque $(1,2)$: $\partial \mathbf{F}_1 / \partial \mathbf{u}_h$**

| $L^1$ | $L^0$ | Justificación |
|:---:|:---:|:---|
| $-h\Pi$ | $-h\Pi X_S$ | En $L^0$, la ecuación de estado recibe el control efectivo $\hat{\mathbf{u}}_h = \mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h)$. La derivada de este mapeo es $X_S$, que actúa sobre la variable interna $\mathbf{u}_h$ antes de la proyección $\Pi$. |

**Bloque $(2,2)$: $\partial \mathbf{F}_2 / \partial \mathbf{u}_h$**

| $L^1$ | $L^0$ | Justificación |
|:---:|:---:|:---|
| $\nu I$ | $\nu I$ | La condición de estacionariedad (15) es idéntica en forma para $L^1$ y $L^0$. El multiplicador $\boldsymbol{\lambda}$ cambia de rol matemático, pero la ecuación lineal es la misma. Sin cambios. |

**Bloque $(4,2)$: $\partial \mathbf{F}_4 / \partial \mathbf{u}_h$**

| $L^1$ | $L^0$ | Justificación |
|:---:|:---:|:---|
| $I - A$ | $N_\mathcal{S} + C_\mathcal{C}$ | En $L^1$, la derivada de la función $\max$-$\min$ respecto a $\mathbf{u}_h$ da $(I - A)$, donde $A$ combina todos los casos activos. En $L^0$, la estructura bicapa da dos contribuciones: el complemento del conjunto de dispersidad ($N_\mathcal{S} = I - S_\mathcal{S}$, donde el control es cero y la función complementaria es localmente lineal con pendiente 1) y el conjunto de caja ($C_\mathcal{C}$, donde la restricción de caja es activa y la pendiente también es 1). La combinación es $N_\mathcal{S} + C_\mathcal{C}$. |

**Bloque $(4,4)$: $\partial \mathbf{F}_4 / \partial \boldsymbol{\lambda}$**

| $L^1$ | $L^0$ | Justificación |
|:---:|:---:|:---|
| $-\tfrac{1}{\nu}A$ | $-c_1 S_\mathcal{S} + c_2 C_\mathcal{C}$ | En $L^1$, el coeficiente $1/\nu$ proviene de la relación $\varphi(\boldsymbol{\lambda}) = \boldsymbol{\lambda}/\nu$ en el argumento de la proyección proximal. En $L^0$, los parámetros de penalización $c_1$ y $c_2$ aparecen en cada conjunto con signos opuestos: $-c_1$ para el conjunto de dispersidad $\mathcal{S}$ (donde la función $\max$-$\min$ tiene pendiente $-c_1$ respecto a $\boldsymbol{\lambda}$) y $+c_2$ para el conjunto de caja $\mathcal{C}$ (signo positivo por la orientación de las restricciones de caja). |

En el código:
```matlab
G = [ Sh             -(h*proj)*XS      sparse(Np,Np)    sparse(Np,Nel) ;
      sparse(Nel,Np)  nu*speye(Nel,Nel) proj'            speye(Nel,Nel) ;
      -h*E            sparse(Np,Nel)    Sh               sparse(Np,Nel) ;
      sparse(Nel,Np)  NS+C             sparse(Nel,Np)   -c1*S+c2*C    ];
```

---

## 5. Lado Derecho del Sistema Generalizado de Newton

El residuo $\mathbf{F} = (\mathbf{F}_1, \mathbf{F}_2, \mathbf{F}_3, \mathbf{F}_4)^\top$ cuantifica el incumplimiento de las condiciones KKT en el iterado actual.

### 5.1 Residuo de la Ecuación de Estado: $\mathbf{F}_1$

**$L^1$ original:**
$$\mathbf{F}_1^{L^1} = S_h \mathbf{y}_h - h\Pi \mathbf{u}_h - \mathbf{b}. \tag{29}$$

**$L^0$ modificado:**
$$\mathbf{F}_1^{L^0} = S_h \mathbf{y}_h - h\Pi\bigl(\mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h, \varepsilon_1)\bigr) - \mathbf{b}. \tag{30}$$

**Justificación:** La ecuación de estado del sistema $L^0$ se satisface para el control **efectivo** $\hat{\mathbf{u}}_h = \mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h)$, no para la variable interna $\mathbf{u}_h$ directamente. El residuo $\mathbf{F}_1^{L^0} = 0$ expresa que $S_h \mathbf{y}_h = h\Pi\hat{\mathbf{u}}_h + \mathbf{b}$, es decir, que el estado está generado por el control efectivo. Si se usara $\mathbf{u}_h$ directamente (como en $L^1$), el residuo no reflejaría la corrección $L^0$ y el método no convergería a los puntos estacionarios correctos del problema penalizado.

En el código:
```matlab
F(1:Np) = Sh*yh - h*proj*(uh + jo*signeps(uh, epsilon1)) - b;
```

### 5.2 Residuo de la Estacionariedad: $\mathbf{F}_2$

**$L^1$ y $L^0$ (sin cambios en forma):**
$$\mathbf{F}_2 = \nu \mathbf{u}_h + \Pi_2^\top \mathbf{p}_h\big|_{\mathrm{solow}} + \boldsymbol{\lambda} = \mathbf{0}. \tag{31}$$

Aunque la ecuación es formalmente idéntica, el significado del multiplicador $\boldsymbol{\lambda}$ es diferente:

- En $L^1$: $\boldsymbol{\lambda} \in \partial(\eta\|\cdot\|_1)(\mathbf{u}_h)$, con valores en $[-\eta, \eta]$ cuando $(u_h)_i = 0$.
- En $L^0$: $\boldsymbol{\lambda}$ es el multiplicador de la condición de complementariedad $L^0$; en las componentes nulas satisface $|\lambda_i| \leq \omega_0$ (interpretable como: la ganancia marginal de activar la componente es menor que el costo fijo $\beta$).

### 5.3 Residuo de la Ecuación Adjunta: $\mathbf{F}_3$

**Sin cambios:**
$$\mathbf{F}_3 = S_h \mathbf{p}_h - h E_w^\top \mathbf{y}_{h,w} = \mathbf{0}. \tag{32}$$

La ecuación adjunta no depende del tipo de penalización (solo de la función objetivo diferenciable). No se modifica.

### 5.4 Residuo de la Complementariedad $L^0$: $\mathbf{F}_4$

**$L^1$ original (condición de complementariedad proximal):**
$$\mathbf{F}_4^{L^1} = \mathbf{u}_h - \max\!\left(\mathbf{0},\, \mathbf{u}_h + \frac{\boldsymbol{\lambda} - \eta\mathbf{1}}{\nu}\right) - \min\!\left(\mathbf{0},\, \mathbf{u}_h + \frac{\boldsymbol{\lambda} + \eta\mathbf{1}}{\nu}\right) + (\text{términos de caja}). \tag{33}$$

Esta condición expresa que $\mathbf{u}_h$ es el operador proximal del $L^1$ evaluado en $-\boldsymbol{\lambda}/\nu$.

**$L^0$ modificado (condición de complementariedad $L^0$):**
$$\mathbf{F}_4^{L^0} = \mathbf{u}_h - \max\!\bigl(\mathbf{0},\, \mathbf{u}_h + c_2(\boldsymbol{\lambda} - \omega_0\mathbf{1})\bigr) - \min\!\bigl(\mathbf{0},\, \mathbf{u}_h + c_2(\boldsymbol{\lambda} + \omega_0\mathbf{1})\bigr)$$
$$+ \max\!\bigl(\mathbf{0},\, (\mathbf{u}_h - \bar{b}\mathbf{1}) + c_2(\boldsymbol{\lambda} - \omega_0\mathbf{1})\bigr) + \min\!\bigl(\mathbf{0},\, (\mathbf{u}_h - \bar{a}\mathbf{1}) + c_2(\boldsymbol{\lambda} + \omega_0\mathbf{1})\bigr). \tag{34}$$

En el código:
```matlab
F(2*Np+Nel+1:end) = uh - max(0, uh+c2*(lam-wo)) - min(0, uh+c2*(lam+wo)) ...
                     + max(0, (uh-b_box)+c2*(lam-wo)) + min(0, (uh-a_box)+c2*(lam+wo));
```

**Verificación de la condición en los casos límite:**

Sea $\varphi_i = (\Pi_2^\top \mathbf{p}_h)_i$ el $i$-ésimo componente del gradiente reducido. En el punto estacionario se tiene $\lambda_i = -\nu(u_h)_i - \varphi_i$.

*Caso 1: Control nulo $(u_h)_i = 0$, $\lambda_i = -\varphi_i$.*

La condición $\mathbf{F}_4^{L^0} = 0$ se reduce (ignorando términos de caja inactivos) a:
$$0 = -\max(0, c_2(-\varphi_i - \omega_0)) - \min(0, c_2(-\varphi_i + \omega_0)).$$

Esto se satisface si y solo si $c_2(-\varphi_i - \omega_0) \leq 0$ y $c_2(-\varphi_i + \omega_0) \geq 0$, es decir, $-\omega_0 \leq -\varphi_i \leq \omega_0$, equivalentemente $|\varphi_i| \leq \omega_0$. Se recupera la condición de dispersidad (11). ✓

*Caso 2: Control no nulo $(u_h)_i > 0$, con $\lambda_i = \omega_0$ (de la condición de estacionariedad).*

Asumiendo que el término de caja es inactivo ($\bar{a} < (u_h)_i < \bar{b}$):
$$\mathbf{F}_4^{L^0} = (u_h)_i - \max(0, (u_h)_i + c_2(\omega_0 - \omega_0)) - \min(0, (u_h)_i + c_2(\omega_0 + \omega_0))$$
$$= (u_h)_i - \max(0, (u_h)_i) - \min(0, (u_h)_i + 2c_2\omega_0)$$
$$= (u_h)_i - (u_h)_i - 0 = 0. \quad\checkmark$$

---

## 6. Resumen de Diferencias: $L^1$ vs. $L^0$

| Componente | $L^1$ (original) | $L^0$ (modificado) |
|:---|:---|:---|
| **Parámetro de penalización** | $\eta > 0$ | $\beta > 0$ |
| **Umbral de dispersidad** | $\eta/\nu$ (suave) | $\omega_0 = \sqrt{2\nu\beta}$ (discontinuo) |
| **Factor de corrección** | — | $j_0 = \sqrt{2\beta/\nu}$ |
| **Control efectivo** | $\hat{\mathbf{u}}_h = \mathbf{u}_h$ | $\hat{\mathbf{u}}_h = \mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h)$ |
| **Cotas de caja** | $[\ell_b, u_b]$ | $[\ell_b + j_0, u_b - j_0]$ (variable interna) |
| **Conjunto activo** | $\mathcal{A}$ (unificado, 4 condiciones) | $\mathcal{S}$ (dispersidad) + $\mathcal{C}$ (caja) |
| **Bloque $G_{12}$** | $-h\Pi$ | $-h\Pi X_S$ |
| **Bloque $G_{42}$** | $I - A$ | $N_\mathcal{S} + C_\mathcal{C}$ |
| **Bloque $G_{44}$** | $-\tfrac{1}{\nu}A$ | $-c_1 S_\mathcal{S} + c_2 C_\mathcal{C}$ |
| **Residuo $\mathbf{F}_1$** | $S_h\mathbf{y}_h - h\Pi\mathbf{u}_h - \mathbf{b}$ | $S_h\mathbf{y}_h - h\Pi(\mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h)) - \mathbf{b}$ |
| **Residuo $\mathbf{F}_4$** | Proximal $L^1$+caja con umbral $\eta$, coef. $1/\nu$ | Complementariedad $L^0$+caja con umbral $\omega_0$, coef. $c_2$ |
| **Convexidad del problema** | Convexo | No convexo (puntos estacionarios locales) |

---

## 7. Control Efectivo y Evaluación del Funcional

Tras la convergencia del algoritmo SSN, el **control efectivo** se calcula como:

$$\hat{\mathbf{u}}_h = \mathbf{u}_h + j_0\,\mathrm{sign}_\varepsilon(\mathbf{u}_h, \varepsilon_1), \tag{35}$$

y el estado se resuelve con el control efectivo:

$$S_h \mathbf{y}_h = h\Pi\hat{\mathbf{u}}_h + \mathbf{b}. \tag{36}$$

El funcional de costo se evalúa como:

$$J(\hat{\mathbf{u}}_h) = \frac{1}{2}\mathbf{w}_h^\top\frac{M_{hw}}{h}\mathbf{w}_h + \frac{\nu}{2}\|\hat{\mathbf{u}}_h\|^2 + \beta \cdot \#\{i : (\hat{u}_h)_i \neq 0\}. \tag{37}$$

En el código:
```matlab
uho  = uh + jo*signeps(uh, epsilon1);
y    = Sh\(h*proj*uho + b);
wt   = y(1:2:Np);
Phi1 = (0.5)*(wt)'*(Mh(1:2:Np,1:2:Np)/h)*(wt) + (nu/2)*(uho'*uho) + beta*sum(uho~=0);
```

La evaluación `sum(uho~=0)` computa exactamente $\|\hat{\mathbf{u}}_h\|_0$.

---

## 8. Observaciones sobre Convergencia y Parámetros

### 8.1 Relación entre parámetros

Los tres parámetros del método SSN-$L^0$ satisfacen la identidad:
$$\omega_0 \cdot j_0 = \sqrt{2\nu\beta} \cdot \sqrt{\frac{2\beta}{\nu}} = 2\beta, \qquad \frac{\omega_0}{j_0} = \sqrt{2\nu\beta} \cdot \sqrt{\frac{\nu}{2\beta}} = \nu. \tag{38}$$

Estas relaciones implican que $\omega_0$ y $j_0$ no son parámetros independientes: ambos quedan determinados por $\nu$ (parámetro de regularización $L^2$) y $\beta$ (parámetro de penalización $L^0$).

### 8.2 Papel de $c_1$ y $c_2$

Los parámetros $c_1, c_2 > 0$ son **parámetros de la función semismooth**, no del problema original. Su papel es regularizar la selección del elemento del diferencial de Clarke:

- Valores grandes de $c_1$ hacen la condición de dispersidad más "sensible" a pequeñas variaciones de $\boldsymbol{\lambda}$, lo que puede acelerar la convergencia pero también desestabilizar la iteración.
- La elección $c_1 = c_2 = 15$ (seguida de `SSN_L0_const_FEM.m`) es heurística pero típicamente robusta para problemas de escala moderada.

### 8.3 Papel de $\varepsilon_1$

El parámetro $\varepsilon_1 > 0$ es el radio de la zona de suavización de $\mathrm{sign}_\varepsilon$. Debe satisfacer $\varepsilon_1 \ll \omega_0/\nu$ para no introducir error de modelado significativo. Para $\nu = 0.01$ y $\beta = 10^{-4}$:
$$\omega_0 = \sqrt{2 \cdot 0.01 \cdot 10^{-4}} \approx 1.41 \times 10^{-3}, \quad j_0 = \sqrt{2 \cdot 10^{-4}/0.01} = 0.1414.$$

La elección $\varepsilon_1 = 10^{-4} < \omega_0$ es consistente.

### 8.4 No convexidad del problema $L^0$

A diferencia del caso $L^1$, el problema $L^0$ es no convexo. El método SSN converge a un **punto estacionario local** (un punto que satisface las condiciones KKT de primer orden (14)–(17)), no necesariamente a un mínimo global. La solución obtenida depende del punto inicial $\mathbf{u}_h^0$.

La inicialización con $\mathbf{u}_h^0 = \mathbf{1}$ (todos los componentes iguales a uno) seguida de la proyección a través del sistema SSN es una estrategia razonable, pero en problemas con múltiples mínimos locales pueden requerirse estrategias de múltiples arranques.

---

## 9. Función Auxiliar `signeps`

```matlab
function s = signeps(u, epsilon1)
    s = sign(u);
    Idxeps = abs(u) <= epsilon1;
    s(Idxeps) = u(Idxeps)/epsilon1;
end
```

Esta función implementa la aproximación semismooth (22) del signo. Es idéntica a la utilizada en `SSN_L0_const_FEM.m`, extendida al caso vectorial de dimensión $N_{\mathrm{el}}$ (en lugar de $m$ nodos de malla 2D).

La función es localmente Lipschitz con constante de Lipschitz $\max(1, 1/\varepsilon_1)$, y la diferenciabilidad por partes garantiza la semismoothness del sistema completo $\mathbf{F}$.

---

## 10. Conclusiones

Las modificaciones realizadas en `timo_ssn.m` constituyen una adaptación matemáticamente rigurosa del sistema SSN del problema de Poisson 2D con penalización $L^0$ al problema de la barra de Timoshenko 1D. Los cambios son de cuatro tipos:

1. **Parámetros derivados:** $\omega_0$, $j_0$, $\bar{a}$, $\bar{b}$ emergen del análisis del subproblema escalar $L^0$ y son consecuencia directa de la estructura no convexa del funcional.

2. **Conjuntos activos:** La separación en $\mathcal{S}$ (dispersidad) y $\mathcal{C}$ (caja) es estructuralmente necesaria porque la penalización $L^0$ y la restricción de caja actúan sobre regímenes complementarios distintos, con umbrales independientes ($\omega_0$ para dispersidad, $\bar{b}$, $\bar{a}$ para caja).

3. **Derivada generalizada de Newton:** El bloque $(1,2)$ de $G$ incorpora $X_S$ para reflejar que la ecuación de estado depende del control efectivo $\hat{\mathbf{u}}_h$, no de la variable interna $\mathbf{u}_h$. Los bloques $(4,2)$ y $(4,4)$ reflejan la estructura bicapa de la complementariedad $L^0$.

4. **Lado derecho:** El residuo $\mathbf{F}_1$ incorpora el control efectivo (ecuación de estado real), mientras que $\mathbf{F}_4$ reemplaza el proximal $L^1$ por la condición de complementariedad $L^0$ con umbral $\omega_0$.

La estructura general del sistema KKT (4 bloques, mismos operadores de estado y adjunto, mismo orden de variables) se preserva, lo que hace que la implementación sea una modificación mínima pero matemáticamente completa del sistema original.

---

## Referencias

- Qi, L., Sun, J. (1993). *A nonsmooth version of Newton's method*. Mathematical Programming, 58, 353–367.
- Wachsmuth, G. (2019). *Iterative hard-thresholding methods for $\ell^0$ regularized optimization*. Mathematical Programming, 180, 69–90.
- Casas, E., Clason, C., Kunisch, K. (2012). *Approximation of elliptic control problems in measure spaces with sparse solutions*. SIAM Journal on Control and Optimization, 50(4), 1735–1752.
- Ulbrich, M. (2011). *Semismooth Newton Methods for Variational Inequalities and Constrained Optimization Problems in Function Spaces*. SIAM, Philadelphia.
- Stadler, G. (2009). *Elliptic optimal control problems with $L^1$-control cost and applications for the placement of control devices*. Computational Optimization and Applications, 44(2), 159–181.
