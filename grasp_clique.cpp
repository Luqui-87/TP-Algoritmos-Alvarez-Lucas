// Compilar:  g++ -O3 -march=native -std=c++17 grasp_clique.cpp -o grasp_clique
// Uso:       ./grasp_clique grafo.clq [tiempo_seg=10] [alpha=-1] [semilla=0] [max_swaps=100] [max_iter=0]
//   tiempo_seg: límite de tiempo en segundos (0 = sin límite de tiempo)
//   alpha     : 0 = goloso, 1 = aleatorio , <0 = alpha aleatorio en [0,0.5] por iteración
//   semilla   : 0 = semilla basada en el reloj
//   max_swaps : intercambios sin mejora que terminan la búsqueda local
//   max_iter  : límite de iteraciones GRASP (0 = sin límite de iteraciones)


#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using u64 = uint64_t;

// Grafo
int n = 0;                 // número de vértices
long long m = 0;           // número de aristas
int W = 0;                 // palabras de 64 bits por fila
vector<u64> bits;          // matriz de adyacencia en bitsets

// Estado de la clique actual (usado por construcción y búsqueda local)
vector<int> cliqueActual;
vector<int> pos;           // posición de cada vértice dentro de cliqueActual
vector<int> miss;          // nº de miembros de la clique NO adyacentes a v
vector<char> inC;          // v pertenece a la clique
vector<long long> tabu;    // iteración hasta la que v es tabú

mt19937_64 rng;


inline bool adj(int u, int v) {
    return (bits[(size_t)u * W + (v >> 6)] >> (v & 63)) & 1ULL;
}

inline const u64* fila(int u) { return &bits[(size_t)u * W]; }

inline void setArista(int u, int v) {
    bits[(size_t)u * W + (v >> 6)] |= 1ULL << (v & 63);
    bits[(size_t)v * W + (u >> 6)] |= 1ULL << (u & 63);
}

bool leerDimacs(const string& ruta) {
    ifstream in(ruta);
    if (!in) {
        cerr << "No se pudo abrir el archivo: " << ruta << "\n";
        return false;
    }
    string linea;
    while (getline(in, linea)) {
        if (linea.empty()) continue;
        istringstream ss(linea);
        char t;
        ss >> t;
        if (t == 'c') continue;
        if (t == 'p') {
            string fmt;
            long long mDecl;
            ss >> fmt >> n >> mDecl;
            W = (n + 63) / 64;
            bits.assign((size_t)n * W, 0ULL);
        } else if (t == 'e') {
            if (n == 0) {
                cerr << "Línea 'e' antes de la línea 'p'.\n";
                return false;
            }
            int u, v;
            ss >> u >> v;
            --u; --v;  // DIMACS es 1-indexado
            if (u < 0 || v < 0 || u >= n || v >= n || u == v) continue;
            if (!adj(u, v)) {
                setArista(u, v);
                ++m;
            }
        }
    }
    return n > 0;
}

void reiniciarEstado() {
    cliqueActual.clear();
    fill(miss.begin(), miss.end(), 0);
    fill(inC.begin(), inC.end(), 0);
}

void agregarVertice(int v) {
    pos[v] = (int)cliqueActual.size();
    cliqueActual.push_back(v);
    inC[v] = 1;
    for (int u = 0; u < n; ++u)
        if (u != v && !adj(v, u)) ++miss[u];
}

void quitarVertice(int v) {
    int p = pos[v], ultimo = cliqueActual.back();
    cliqueActual[p] = ultimo;
    pos[ultimo] = p;
    cliqueActual.pop_back();
    inC[v] = 0;
    for (int u = 0; u < n; ++u)
        if (u != v && !adj(v, u)) --miss[u];
}


// g(v) = nº de vecinos de v dentro de la lista de candidatos actual.
void construir(double alpha) {
    reiniciarEstado();

    vector<u64> cl(W, ~0ULL);  // bitset de candidatos
    //v >> 6 desplaza los bits 6 lugares a la derecha, lo que equivale
    // exactamente a v / 64 (nos dice en qué bloque está el vértice v).
    if (n % 64) cl[W - 1] = (1ULL << (n % 64)) - 1ULL;

    vector<int> cand(n);
    iota(cand.begin(), cand.end(), 0);
    vector<int> gval(n), rcl;

    while (!cand.empty()) {
        int gmax = -1, gmin = n + 1;
        for (int v : cand) {
            const u64* r = fila(v);
            int d = 0;
            for (int w = 0; w < W; ++w) d += __builtin_popcountll(r[w] & cl[w]);
            gval[v] = d;
            gmax = max(gmax, d);
            gmin = min(gmin, d);
        }
        double umbral = gmax - alpha * (gmax - gmin);
        rcl.clear();
        for (int v : cand)
            if (gval[v] >= umbral) rcl.push_back(v);

        int v = rcl[rng() % rcl.size()];
        agregarVertice(v);

        const u64* r = fila(v);
        //la lista de candidatos va a estar limitada por el vecindario del vertice agregado
        for (int w = 0; w < W; ++w) cl[w] &= r[w];

        size_t k = 0;  // quedarse con candidatos adyacentes a toda la clique
        for (int u : cand)
            if ((cl[u >> 6] >> (u & 63)) & 1ULL) cand[k++] = u;
        cand.resize(k);
    }
}


vector<int> busquedaLocal(int maxSwaps) {
    fill(tabu.begin(), tabu.end(), 0);
    vector<int> mejorLocal = cliqueActual;
    vector<int> cands;
    long long iter = 0;
    int sinMejora = 0;

    while (sinMejora < maxSwaps) {
        ++iter;

        // Fase de agregado: vértices adyacentes a toda la clique
        cands.clear();
        for (int u = 0; u < n; ++u)
            if (!inC[u] && miss[u] == 0) cands.push_back(u);
        if (!cands.empty()) {
            agregarVertice(cands[rng() % cands.size()]);
            if (cliqueActual.size() > mejorLocal.size()) {
                mejorLocal = cliqueActual;
                sinMejora = 0;
            }
            continue;
        }

        // Fase de intercambio: u no adyacente a exactamente un miembro w
        cands.clear();
        for (int u = 0; u < n; ++u)
            if (!inC[u] && miss[u] == 1 && tabu[u] <= iter) cands.push_back(u);
        if (cands.empty()) break;

        int u = cands[rng() % cands.size()];
        int w = -1;
        for (int c : cliqueActual)
            if (!adj(u, c)) { w = c; break; }

        quitarVertice(w);
        agregarVertice(u);
        tabu[w] = iter + 7 + (long long)(rng() % 10);  // w no vuelve enseguida
        ++sinMejora;
    }
    return mejorLocal;
}

vector<int> grasp(double limiteTiempo, double alphaFijo, int maxSwaps,
                  long long maxIter, long long& totalIter) {
    using reloj = chrono::steady_clock;
    auto inicio = reloj::now();
    auto transcurrido = [&]() {
        return chrono::duration<double>(reloj::now() - inicio).count();
    };

    vector<int> mejor;
    totalIter = 0;

    while ((limiteTiempo <= 0 || transcurrido() < limiteTiempo) &&
           (maxIter <= 0 || totalIter < maxIter)) {
        // alpha aleatorio en [0,0.5)
        double alpha = (alphaFijo < 0.0)
                           ? 0.5 * ((rng() >> 11) * (1.0 / 9007199254740992.0))
                           : alphaFijo;
        construir(alpha);
        vector<int> cand = busquedaLocal(maxSwaps);
        ++totalIter;
        if (cand.size() > mejor.size()) {
            mejor = cand;
    }
    return mejor;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Uso: " << argv[0]
             << " archivo.clq [tiempo_seg=10] [alpha=-1] [semilla=0] [max_swaps=100] [max_iter=0]\n";
        return 1;
    }
    string ruta = argv[1];
    double limiteTiempo = (argc > 2) ? atof(argv[2]) : 10.0;
    double alpha        = (argc > 3) ? atof(argv[3]) : -1.0;
    uint64_t semilla    = (argc > 4) ? strtoull(argv[4], nullptr, 10) : 0;
    int maxSwaps        = (argc > 5) ? atoi(argv[5]) : 100;
    long long maxIter   = (argc > 6) ? atoll(argv[6]) : 0;
    if (limiteTiempo <= 0 && maxIter <= 0) {
        cerr << "Debe indicarse un límite de tiempo (> 0) o de iteraciones (> 0).\n";
        return 1;
    }
    if (semilla == 0) semilla = chrono::steady_clock::now().time_since_epoch().count();

    if (!leerDimacs(ruta)) return 1;

    rng.seed(semilla);
    pos.assign(n, 0);
    miss.assign(n, 0);
    inC.assign(n, 0);
    tabu.assign(n, 0);

    long long totalIter = 0;
    vector<int> mejor = grasp(limiteTiempo, alpha, maxSwaps, maxIter, totalIter);
    sort(mejor.begin(), mejor.end());

    cout << "\nMejor clique encontrada: tamaño " << mejor.size() << "\n";
    cout << "los vertices de la clique son: ";
    for (size_t i = 0; i < mejor.size(); ++i) {
        if (i > 0) cout << ' ';
        cout << mejor[i] + 1;
    }
    cout << "\n";
    return 0;
}
