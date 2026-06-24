#include "mpi.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <fstream>
#include <algorithm>
#include "TSP.h"

using namespace std;

// Calcola la distanza tra due punti (basata sulla funzione precedente)
double distL1(pair<double, double> p1, pair<double, double> p2) {
    return sqrt(pow(p1.first - p2.first, 2) + pow(p1.second - p2.second, 2));
}

// Costruisce la matrice N x N contenente tutte le distanze incrociate
vector<vector<double>> build_distance_matrix(const vector<pair<double, double>>& cities) {
    int n = cities.size();
    vector<vector<double>> matrix(n, vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            matrix[i][j] = distL1(cities[i], cities[j]);
        }
    }
    return matrix;
}

int main(int argc, char* argv[]) {
    int size, rank;
    
    // Inizializzazione ambiente MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    int n_cities = 110;
    vector<double> flat_coords(n_cities * 2);

    // 1. Lettura Dati (eseguita solo dal rank 0)
    if (rank == 0) {
        ifstream in("cap_prov_ita.dat");
        if (!in) {
            cerr << "Errore: impossibile aprire cap_prov_ita.dat" << endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        for (int i = 0; i < n_cities; ++i) {
            in >> flat_coords[2 * i] >> flat_coords[2 * i + 1];
        }
        in.close();
    }

    // 2. Broadcast delle coordinate a tutti i Continenti
    // flat_coords è un array contiguo, perfetto per essere trasmesso con MPI_Bcast
    MPI_Bcast(flat_coords.data(), n_cities * 2, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    // Ricostruzione del vettore di pair locale per ogni nodo
    vector<pair<double, double>> cities(n_cities);
    for (int i = 0; i < n_cities; ++i) {
        cities[i] = {flat_coords[2 * i], flat_coords[2 * i + 1]};
    }

    // Costruzione matrice delle distanze
    vector<vector<double>> dist_matrix = build_distance_matrix(cities);

    // 3. Setup Parametri Algoritmo Genetico
    int pop_size = 300;
    int n_gen = 10000;
    int n_migr = 25;           // Scambio ogni ## generazioni
    double p_crossover = 0.80;
    double p_mutation = 0.10;
    
    // Generazione di seed indipendenti per garantire diversità in ogni Continente
    unsigned int local_seed = 12345 + rank * 10; 

    // Inizializzazione popolazione locale
    Population pop(pop_size, n_cities, dist_matrix, local_seed);

    // Assegna a tutti gli individui iniziali la "nazionalità" locale
    pop.SetInitialOrigin(rank);

    if (rank == 0) {
        cout << ">>> Avvio simulazione TSP Parallela (" << size << " Continenti)" << endl;
    }

    // Vettori per lo storico locale ---
    vector<double> history_best;
    vector<double> history_half_avg;
    vector<int> history_origin;
    history_best.reserve(n_gen);
    history_half_avg.reserve(n_gen);

    // 4. Ciclo Evolutivo
    for (int gen = 1; gen <= n_gen; ++gen) {
        pop.Evolve(p_crossover, p_mutation);

        // --- MIGRAZIONE ---
        if (gen % n_migr == 0) {
            vector<int> mig_order(size);
            
            // Il rank 0 decide la topologia dell'anello di scambio
            if (rank == 0) {
                for (int i = 0; i < size; ++i) mig_order[i] = i;
                mt19937 g(local_seed + gen); 
                shuffle(mig_order.begin(), mig_order.end(), g);
            }
            
            // Condivisione dell'ordine di migrazione
            MPI_Bcast(mig_order.data(), size, MPI_INTEGER, 0, MPI_COMM_WORLD);
            
            int send_to = -1;
            int recv_from = -1;
            for (int i = 0; i < size; ++i) {
                if (mig_order[i] == rank) {
                    send_to = mig_order[(i + 1) % size];
                    recv_from = mig_order[(i - 1 + size) % size];
                }
            }
            
            // Creazione del "Pacchetto Dati": percorso (110) + origine (1) = 111 elementi
            vector<int> send_buffer = pop.GetBest().path;
            send_buffer.push_back(pop.GetBest().origin_rank); 
            
            vector<int> recv_buffer(n_cities + 1);
            
            MPI_Request req;
            
            // Invio asincrono (Isend) per prevenire deadlock, Ricezione bloccante (Recv)
            MPI_Isend(send_buffer.data(), n_cities + 1, MPI_INTEGER, send_to, 1, MPI_COMM_WORLD, &req);
            MPI_Recv(recv_buffer.data(), n_cities + 1, MPI_INTEGER, recv_from, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            MPI_Wait(&req, MPI_STATUS_IGNORE);
            
            // Estrazione dell'origine dall'ultimo elemento del buffer e rimozione
            int received_origin = recv_buffer.back();
            recv_buffer.pop_back(); 
            
            // Integrazione del campione alieno nella popolazione locale
            pop.ReplaceWorst(recv_buffer, received_origin);
        }

        // Salvataggio dati in RAM ---
        history_best.push_back(pop.GetBest().fitness);
        history_half_avg.push_back(pop.GetBestHalfAverage());
        history_origin.push_back(pop.GetBest().origin_rank);
        
    }

    // Ogni rank crea un file col proprio numero nel nome
    string filename = "history_continent_" + to_string(rank) + ".dat";
    ofstream out_hist(filename);
    out_hist << "# Gen | Miglior_L(1) | Media_L(1) | Origin_Rank\n";
    for (int gen = 0; gen < n_gen; ++gen) {
        out_hist << (gen + 1) << " " 
                 << history_best[gen] << " " 
                 << history_half_avg[gen] << " "
                 << history_origin[gen] << "\n";
    }
    out_hist.close();

    // 5. Raccolta Dati (Gather) alla fine dell'evoluzione
    double my_best_fitness = pop.GetBest().fitness;
    vector<int> my_best_path = pop.GetBest().path;
    
    vector<double> all_fitnesses;
    vector<int> all_paths;
    
    if (rank == 0) {
        all_fitnesses.resize(size);
        all_paths.resize(size * n_cities);
    }

    // Tutti i rank inviano la loro miglior fitness al rank 0
    MPI_Gather(&my_best_fitness, 1, MPI_DOUBLE, all_fitnesses.data(), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    
    // Tutti i rank inviano il loro miglior percorso al rank 0
    MPI_Gather(my_best_path.data(), n_cities, MPI_INTEGER, all_paths.data(), n_cities, MPI_INTEGER, 0, MPI_COMM_WORLD);

    // 6. Analisi Finale (eseguita dal rank 0)
    if (rank == 0) {
        int best_continent = 0;
        for (int i = 1; i < size; ++i) {
            if (all_fitnesses[i] < all_fitnesses[best_continent]) {
                best_continent = i;
            }
        }
        
        cout << "Evoluzione terminata. Risultati dei Continenti:" << endl;
        for (int i = 0; i < size; ++i) {
            cout << "Continente " << i << ": L(1) = " << all_fitnesses[i];
            if (i == best_continent) cout << " *** VINCITORE ***";
            cout << endl;
        }
        
        // Salvataggio del percorso migliore assoluto
        ofstream out_path("path_best_parallel.dat");
        int offset = best_continent * n_cities;
        for (int i = 0; i < n_cities; ++i) {
            int city_idx = all_paths[offset + i];
            out_path << cities[city_idx].first << " " << cities[city_idx].second << endl;
        }
        // Chiusura geometrica del percorso
        int first_city_idx = all_paths[offset];
        out_path << cities[first_city_idx].first << " " << cities[first_city_idx].second << endl;
        out_path.close();
        
        cout << "Il percorso migliore globale è stato salvato in 'path_best_parallel.dat'" << endl;
    }

    MPI_Finalize();
    return 0;
}