# Poisson2D-MDF-MEF-Mathematica
Solución analítica (Fourier) y análisis comparativo MDF vs. MEF de la ecuación de Poisson 2D en Wolfram Mathematica.
# Conducción de calor 2D con fuente interna (Ecuación de Poisson 2D): Solución analítica, MDF y MEF en Wolfram Mathematica

Repositorio del trabajo académico de la asignatura **Análisis Numérico II** — Escuela Profesional de Matemática, Facultad de Ciencias, Universidad Nacional Jorge Basadre Grohmann (UNJBG), Tacna, Perú.

---

## Descripción del problema

Se modela la conducción estacionaria de calor en una placa cuadrada homogénea e isotrópica $\Omega = (0,1) \times (0,1)$ con conductividad térmica constante $k > 0$, generación interna uniforme de calor $\dot{q} > 0$ y temperatura fija en cero en toda su frontera:

$$\frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} = -\frac{\dot{q}}{k}, \quad (x,y) \in (0,1) \times (0,1)$$

sujeta a las condiciones de frontera homogéneas de Dirichlet:

$$T(0,y) = 0, \quad T(1,y) = 0, \quad T(x,0) = 0, \quad T(x,1) = 0$$

Para la experimentación numérica se fija la razón adimensional $q_0 = \dot{q}/k = 1$.

---

## Métodos implementados

1. **Solución analítica (Referencia exacta):** Expansión en autofunciones del operador laplaciano mediante la serie doble de Fourier de senos sobre índices impares (truncada en 50 términos impares para precisión de máquina) y verificación con `NDSolveValue`:
   $$T(x,y) = \frac{16}{\pi^4} \sum_{p=1}^{\infty} \sum_{q=1}^{\infty} \frac{\sin\bigl((2p-1)\pi x\bigr)\sin\bigl((2q-1)\pi y\bigr)}{(2p-1)(2q-1)\left[(2p-1)^2 + (2q-1)^2\right]}$$
2. **Método de Diferencias Finitas (MDF):** Esquema centrado de 5 puntos ($Au = b$, con término fuente $h^2 q_0$) implementado mediante ensamblaje disperso (`SparseArray`) y resolución directa (`LinearSolve`) en mallas $5\times 5$, $10\times 10$, $20\times 20$ y $40\times 40$.
3. **Método de elementos finitos (MEF):** Discretización sobre mallas triangulares lineales (`TriangleElement`, orden 1) utilizando el paquete `NDSolve`FEM`` (`ToElementMesh` + `NDSolveValue`).

---

## Resumen de Resultados (Malla más fina: $40 \times 40$, $h = 0.0256$)

* **Temperatura máxima en el centro $(0.5, 0.5)$:** $T_{\text{Exacta}} \approx 0.073671$

| Método | Error máximo ($E_\infty$) | Error cuadrático ($E_2$) | Orden experimental ($p$) |
| :--- | :---: | :---: | :---: |
| **MDF (5 puntos)** | $3.82 \times 10^{-5}$ | $2.28 \times 10^{-5}$ | $1.99$ |
| **MEF (Triángulos P1)** | $2.69 \times 10^{-5}$ | $5.87 \times 10^{-6}$ | $2.40$ |

Ambos métodos verifican la convergencia cuadrática $\mathcal{O}(h^2)$ al refinar la malla, destacándose el MEF por obtener un error cuadrático $E_2$ casi cuatro veces menor que el MDF para el mismo paso de discretización.

---

## Estructura del repositorio

```text
├── Poisson2D_MDF_MEF.nb          # Cuaderno completo y comentado en Wolfram Mathematica
├── README.md                     # Documentación del repositorio
└── figuras/
    ├── 01_Perfil_1D.pdf          # Corte transversal en y = 0.5 (Exacta vs MDF vs MEF)
    ├── 02_Contorno_Isotermas.pdf # Mapa de curvas de nivel / isotermas
    ├── 03_Mallas_2D.pdf          # Malla cuadrada (MDF) vs malla triangular (MEF)
    ├── 04_Convergencia_LogLog.pdf# Gráfica Log-Log de E_inf vs paso h
    ├── 05_Superficie_3D_Exacta.jpg # Superficie 3D de temperatura exacta
    ├── 06_Mallas_3D.jpg          # Mallas proyectadas sobre las superficies 3D
    ├── 07_Interseccion_3D.jpg    # Superposición 3D (Exacta, MEF y nodos MDF)
    └── 08_Errores_3D.jpg         # Mapas 3D de error absoluto |T_num - T_exacta|
