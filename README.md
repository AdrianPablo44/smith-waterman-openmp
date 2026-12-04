# Smith–Waterman con OpenMP

Este repositorio acompaña el artículo [Implementación de Smith–Waterman mediante una estrategia wavefront con OpenMP](formato/articulo_smith_waterman_openmp.tex). Presenta una implementación en C del alineamiento local de Smith–Waterman, organiza el llenado de la matriz por antidiagonales (*wavefront*) y distribuye las celdas independientes de cada onda entre hilos mediante OpenMP.

El artículo explica la recurrencia, los límites de cada antidiagonal, la sincronización entre ondas, el almacenamiento de la matriz y el traceback. Su enfoque es funcional y arquitectónico: no incluye una comparación de tiempos ni afirma que la paralelización produzca aceleración.

## Algoritmo

Para cada celda interior `H[i][j]`, se elige el máximo entre cero y los puntajes obtenidos desde las celdas superior, izquierda y diagonal superior izquierda. El esquema de puntuación del programa es:

- Coincidencia: `+2`.
- Desajuste: `-1`.
- Hueco: `-2`.

Las celdas con el mismo valor de `i + j` forman una antidiagonal. Se calculan concurrentemente y una barrera implícita de OpenMP asegura que una onda termine antes de comenzar la siguiente. El llenado de la matriz es `O(mn)` en tiempo y la matriz completa ocupa `O(mn)` memoria. La búsqueda de la primera celda con puntaje máximo y la reconstrucción del alineamiento se realizan secuencialmente.

## Requisitos

- GCC con soporte para OpenMP.
- LaTeX con `latexmk` y `pdflatex` para compilar el artículo.

## Compilar y ejecutar el programa

Desde la raíz del repositorio:

```sh
gcc -O2 -fopenmp programas/smith-waterman.c -o smith-waterman
```

Si no se pasan argumentos, el programa usa `AGCT` y `AGT`:

```sh
./smith-waterman
```

También se pueden proporcionar las secuencias como argumentos:

```sh
./smith-waterman AAACGT AAAGT
```

El programa imprime las secuencias, el puntaje máximo y el alineamiento reconstruido. Para elegir el número de hilos, establece `OMP_NUM_THREADS`; por ejemplo:

```sh
OMP_NUM_THREADS=4 ./smith-waterman AAACGT AAAGT
```

## Compilar el artículo

```sh
cd formato
latexmk -pdf -interaction=nonstopmode -halt-on-error articulo_smith_waterman_openmp.tex
```

El PDF se genera en `formato/articulo_smith_waterman_openmp.pdf`.

## Estructura

- `formato/articulo_smith_waterman_openmp.tex`: artículo sobre la implementación wavefront con OpenMP.
- `formato/ieeeconf.cls` y archivos auxiliares de `formato/`: clase y recursos LaTeX.
- `programas/smith-waterman.c`: implementación en C, con traceback secuencial.

**Nota para publicar:** comprueba que `programas/smith-waterman.c` esté versionado en el repositorio; ese archivo es necesario para ejecutar el comando de compilación del programa.
