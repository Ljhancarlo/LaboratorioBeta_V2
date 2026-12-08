# Laboratorio de la distribución Beta

Aplicación en R Shiny para estudiar la **distribución Beta continua**, correspondiente al Tema 11 del archivo original. Está pensada para aprender el tema y para resolver cálculos estadísticos reproducibles.

## Archivos

- `app.R`: versión completa y comentada. La lógica está primero y la sección `INTERFAZ GRÁFICA (UI)` aparece al final.
- `app_presentacion.R`: la misma aplicación sin comentarios en el código, lista para presentar.
- Desde **Código explicado**, la app muestra y descarga un script R con los valores y el problema que estén seleccionados.

## Instalación y ejecución

1. Instale R y RStudio si todavía no los tiene.
2. En la consola de R, ejecute una sola vez:

   ```r
   install.packages(c("shiny", "bslib", "ggplot2"))
   ```

3. Abra `app.R` en RStudio y pulse **Run App**. Para abrir la versión sin comentarios, ejecute `shiny::runApp("ruta/a/outputs/app_presentacion.R")`. La carpeta `outputs` abre la versión comentada.
4. Para cerrar la app, use **Esc** en RStudio o cierre la ventana que abrió Shiny.

Si faltan paquetes, la app indica cuáles instalar y muestra el comando. No instala programas en segundo plano.

La página ahora se desplaza verticalmente y reorganiza las tarjetas según el ancho de la ventana. Las tablas pueden desplazarse dentro de su tarjeta si son más anchas que la pantalla.

## Qué hace cada sección

- **Inicio:** explica el modelo y ofrece una lectura rápida de la forma de la curva.
- **Calculadora:** obtiene esperanza, varianza, desviación estándar, moda, asimetría, exceso de curtosis, probabilidades y cuantiles. Sombrea el intervalo y permite descargar el gráfico PNG y el resumen CSV.
- **Comparar escenarios:** superpone tres distribuciones Beta y compara media, desviación, moda y probabilidad para el intervalo elegido.
- **Ejercicio guiado:** resuelve Beta(4, 2) paso a paso y contrasta el resultado con la función de R.
- **Simulación:** genera una muestra con semilla reproducible, compara histograma y densidad teórica, compara las distribuciones acumuladas y descarga los datos CSV.
- **Ajuste a datos:** permite escribir o pegar observaciones por teclado, o leer un CSV y seleccionar una columna numérica. Estima α y β por máxima verosimilitud e informa intervalos de confianza aproximados, log-verosimilitud, AIC, BIC y distancia D de Kolmogórov-Smirnov.
- **Fórmulas:** reúne la función beta y sus identidades, densidad, acumulada, probabilidades de cola e intervalos, cuantiles, transformación a otro soporte, momentos, moda y casos de borde, asimetría, curtosis, entropía, estimación por momentos y máxima verosimilitud, intervalos aproximados, AIC/BIC y la extensión Beta-Binomial. Cada tarjeta incluye una explicación breve y la función de R relacionada.
- **Código explicado:** muestra el script para los valores actuales y permite descargarlo para modificarlo o ejecutarlo por partes.

### Ingresar observaciones por teclado

En **Ajuste a datos**, escribe o pega al menos tres proporciones entre 0 y 1. Se aceptan estos formatos:

```text
0.12, 0.35, 0.74
```

También se puede poner un valor por línea. Si se usa coma decimal, separar los valores con punto y coma:

```text
0,12; 0,35; 0,74
```

Cuando el cuadro manual contiene datos, la app usa esos valores. Si está vacío, usa el archivo CSV seleccionado. La app avisa si detecta texto no numérico, menos de tres observaciones o valores fuera de `(0, 1)`.

## Ejercicio resuelto

Sea `X ~ Beta(4, 2)`. Se pide hallar `E(X)`, `Var(X)`, la moda y `P(0.2 ≤ X ≤ 0.7)`.

1. La constante beta es `B(4,2) = Γ(4)Γ(2)/Γ(6) = 1/20`.
2. La densidad queda `f(x) = 20 x³(1 − x)`, para `0 < x < 1`.
3. La esperanza es `4/(4+2) = 2/3 ≈ 0.6667`.
4. La varianza es `4·2 / [(4+2)²(4+2+1)] = 8/252 = 2/63 ≈ 0.031746`. La desviación estándar es aproximadamente `0.1782`.
5. La moda es `(4−1)/(4+2−2) = 0.75`.
6. Al integrar la densidad, `F(x) = 5x⁴ − 4x⁵`. Entonces `F(0.7) = 0.52822` y `F(0.2) = 0.00672`.
7. Por tanto, `P(0.2 ≤ X ≤ 0.7) = F(0.7) − F(0.2) = 0.5215`, o **52.15%**.

Verificación directa en R:

```r
pbeta(0.7, shape1 = 4, shape2 = 2) -
  pbeta(0.2, shape1 = 4, shape2 = 2)
```

`pbeta()` calcula la probabilidad acumulada de la Beta. Para la probabilidad entre dos límites, se restan las acumuladas; la app escoge la cola numéricamente más estable para reducir errores cuando el intervalo cae en una cola pequeña.

## Fórmulas de referencia

Para `X ~ Beta(α, β)` y `α > 0`, `β > 0`, la pestaña **Fórmulas** contiene la referencia extendida y las funciones de R asociadas. Las relaciones principales son:

- Densidad: `f(x) = x^(α−1)(1−x)^(β−1) / B(α,β)`, con `0 < x < 1`.
- Esperanza: `E(X) = α/(α+β)`.
- Varianza: `Var(X) = αβ/[(α+β)²(α+β+1)]`.
- Moda interior: `(α−1)/(α+β−2)`, cuando ambos parámetros superan 1.
- Acumulada: `P(X ≤ x) = pbeta(x, α, β)`.
- Cuantil: `qbeta(p, α, β)`, para `0 ≤ p ≤ 1`.
- Simulación: `rbeta(n, α, β)`.

También se incluyen los momentos de orden superior, asimetría, exceso de curtosis, entropía, el método de momentos, las ecuaciones de máxima verosimilitud y los criterios AIC/BIC.

## Casos especiales y límites del modelo

- Los parámetros deben ser positivos y finitos. La app valida las entradas y presenta un mensaje cuando no cumplen la condición.
- La variable está entre 0 y 1. Los límites 0 y 1 son válidos para probabilidades y cuantiles, aunque la densidad pueda ser infinita en un extremo.
- `α = β = 1` produce una distribución uniforme. Si ambos parámetros son mayores que 1, hay una moda interior. Si alguno es menor que 1, la densidad puede divergir cerca de 0 o 1; la app advierte que el recorte, cuando se aplica, afecta solo al dibujo. Las probabilidades se calculan sin recorte.
- En un intervalo, el límite inferior no puede exceder al superior. La app solicita corregirlo en lugar de cambiarlo silenciosamente.
- Para ajustar datos con la Beta estándar, cada observación utilizada debe estar estrictamente entre 0 y 1. Se excluyen y cuentan los valores faltantes o infinitos. Los ceros, unos o datos fuera del soporte se informan: pueden requerir revisar redondeos, censura o un modelo Beta inflado en cero/uno.
- El ajuste MLE numérico busca parámetros entre `10⁻⁸` y `10⁸`. Si el optimizador llega a ese límite, la interfaz lo indica. Las muestras constantes no tienen un ajuste Beta finito estable.
- Los intervalos de confianza MLE son aproximaciones asintóticas de Wald en escala logarítmica. Con muestras pequeñas o estimaciones cerca del límite numérico, deben interpretarse con cautela.
- La app informa la distancia D de Kolmogórov-Smirnov como diagnóstico descriptivo. No da un p-valor KS, porque su referencia usual no es válida cuando los parámetros se estiman con los mismos datos.

Esta es una herramienta estadística interactiva especializada en la familia Beta. Puede analizar distintos parámetros y muestras que cumplan las condiciones del modelo; no reemplaza una aplicación estadística universal. Para observaciones que incluyan ceros o unos se necesita revisar el origen de esos valores y posiblemente usar una Beta inflada en cero/uno o un modelo con censura.

## Estructura del código

En `app.R` los comentarios delimitan los bloques para facilitar su lectura:

0. Paquetes, validación y funciones numéricas estables.
1. Momentos, asimetría, curtosis y clasificación de la forma.
2. Curvas, sombreado y estimación MLE.
3. Servidor: validaciones reactivas, cálculos, gráficos, simulación, entrada manual/CSV y descargas.
4. Interfaz Shiny al final del archivo, bajo el comentario `INTERFAZ GRÁFICA (UI)`.
5. Inicio con `shinyApp(ui, server)`.
