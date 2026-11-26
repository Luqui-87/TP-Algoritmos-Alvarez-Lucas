# GRASP para el problema de la clique máxima

Implementación en C++17 de una metaheurística GRASP con construcción aleatorizada (RCL), búsqueda local con movimientos de agregado e intercambio (1,1), lista tabú y representación del grafo mediante bitsets de 64 bits, evaluada sobre instancias del benchmark DIMACS[cite: 15, 16, 17, 20].

## Compilación

```bash
g++ -O3 -march=native -std=c++17 grasp_clique.cpp -o grasp_clique
```[cite: 15, 20]

## Uso

```bash
./grasp_clique <grafo_dimacs> <tiempo_seg> <alpha> <semilla> <max_swaps> <max_iter>
```[cite: 20]
