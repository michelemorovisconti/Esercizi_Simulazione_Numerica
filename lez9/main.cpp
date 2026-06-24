#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <fstream>
#include "TSP.h"

using namespace std;

// Funzione per calcolare la distanza L(1) tra due punti nel piano
double distL1(pair<double, double> p1, pair<double, double> p2) {
    return sqrt(pow(p1.first - p2.first, 2) + pow(p1.second - p2.second, 2));
}

// Genera N città posizionate casualmente su una circonferenza di raggio R
vector<pair<double, double>> generate_circle(int n, double r, unsigned int seed) {
    mt19937 rng(seed);
    uniform_real_distribution<double> dist(0.0, 2.0 * M_PI);
    vector<pair<double, double>> cities(n);
    
    for (int i = 0; i < n; ++i) {
        double theta = dist(rng);
        cities[i] = {r * cos(theta), r * sin(theta)};
    }
    return cities;
}

// Genera N città posizionate casualmente all'interno di un quadrato di lato L
vector<pair<double, double>> generate_square(int n, double l, unsigned int seed) {
    mt19937 rng(seed);
    uniform_real_distribution<double> dist(-l / 2.0, l / 2.0);
    vector<pair<double, double>> cities(n);
    
    for (int i = 0; i < n; ++i) {
        cities[i] = {dist(rng), dist(rng)};
    }
    return cities;
}

// Costruisce la matrice N x N contenente tutte le distanze incrociate
vector<vector<double>> build_distance_matrix(const vector<pair<double, double>>& cities) {
    int n = cities.size();
    vector<vector<double>> matrix(n, vector<double>(n, 0.0)); // matrice 34x34 inizializzata a 0.0
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            matrix[i][j] = distL1(cities[i], cities[j]);
        }
    }
    return matrix;
}

// Gestisce la simulazione per un dato set di città e salva i risultati su file
void run_simulation(const string& name, const vector<pair<double, double>>& cities, unsigned int seed) {
    // Parametri della simulazione
    int pop_size = 100;
    int n_gen = 2000;
    double p_crossover = 0.80; // 80%
    double p_mutation = 0.10;  // 10% (compensato dall'elitismo)

    vector<vector<double>> dist_matrix = build_distance_matrix(cities);
    Population pop(pop_size, cities.size(), dist_matrix, seed);

    ofstream out_loss("loss_" + name + ".dat");
    
    cout << ">>> Avvio simulazione TSP per scenario: " << name << endl;
    for (int i = 0; i < n_gen; ++i) {
        pop.Evolve(p_crossover, p_mutation);
        
        // Output per il grafico di L(1): [Generazione] [Migliore] [Media 50%] [Media 25%]
        out_loss << i << " " 
                 << pop.GetBest().fitness << " " 
                 << pop.GetBestHalfAverage() << " "
                 << pop.GetBestQuarterAverage() << endl;
                 
        if ((i + 1) % 100 == 0) {
            cout << "Generazione " << i + 1 << " completata | Miglior L(1) attuale: " << pop.GetBest().fitness << endl;
        }
    }
    out_loss.close();

    // Output per il grafico cartesiano: salva in ordine le (x, y) del percorso migliore
    ofstream out_path("path_" + name + ".dat");
    Individual best = pop.GetBest();
    for (int city_idx : best.path) { // range-based for loop: city_idx = variabile locale (assume il valore degli elementi) , best.pat = range 
        out_path << cities[city_idx].first << " " << cities[city_idx].second << endl;
    }
    // Stampa di nuovo la prima città per chiudere geometricamente l'anello nel grafico
    out_path << cities[best.path[0]].first << " " << cities[best.path[0]].second << endl;
    out_path.close();
    
    cout << "Simulazione completata. Risultati scritti in 'loss_" << name << ".dat' e 'path_" << name << ".dat'." << endl << endl;
}

int main() {
    int n_cities = 34;
    unsigned int base_seed = 12345;

    // 1. Test con 34 città disposte su una circonferenza
    vector<pair<double, double>> cities_circle = generate_circle(n_cities, 1.0, base_seed);
    run_simulation("circle", cities_circle, base_seed);

    // 2. Test con 34 città all'interno di un quadrato
    // Uso un seed diverso per generare le coordinate e gestire la popolazione
    vector<pair<double, double>> cities_square = generate_square(n_cities, 2.0, base_seed + 10);
    run_simulation("square", cities_square, base_seed + 10);

    return 0;
}

/*
// Funzione di test che restituisce la miglior fitness finale
double run_single_test(const vector<pair<double, double>>& cities, int pop_size, double p_cross, double p_mut, unsigned int seed) {
    vector<vector<double>> dist_matrix = build_distance_matrix(cities);
    Population pop(pop_size, cities.size(), dist_matrix, seed);
    
    for (int i = 0; i < 1500; ++i) { // 1500 generazioni di test
        pop.Evolve(p_cross, p_mut);
    }
    return pop.GetBest().fitness;
}

int main() {
    int n_cities = 34;
    vector<pair<double, double>> cities_circle = generate_circle(n_cities, 1.0, 12345);
    
    // I parametri che vogliamo testare
    vector<int> pop_sizes = {100, 300, 500};
    vector<double> mutation_rates = {0.10, 0.30, 0.50};
    double fixed_crossover = 0.80;
    int n_trials = 5; // Quante volte ripetere lo stesso test per fare la media
    
    cout << "Avvio Grid Search per il caso Circonferenza..." << endl;
    cout << "Pop_Size\tMutation_Rate\tAvg_Best_L1\tMin_Best_L1" << endl;
    cout << "--------------------------------------------------------" << endl;

    for (int pop_size : pop_sizes) {
        for (double p_mut : mutation_rates) {
            
            double sum_best = 0.0;
            double min_best = 1e9; // Salva il picco migliore assoluto
            
            for (int trial = 0; trial < n_trials; ++trial) {
                // Cambiamo seed ad ogni trial per variare l'inizializzazione
                unsigned int current_seed = 12345 + trial * 100; 
                double final_fitness = run_single_test(cities_circle, pop_size, fixed_crossover, p_mut, current_seed);
                
                sum_best += final_fitness;
                if (final_fitness < min_best) {
                    min_best = final_fitness;
                }
            }
            
            double avg_best = sum_best / n_trials;
            cout << pop_size << "\t\t" << p_mut * 100 << "%\t\t" << avg_best << "\t\t" << min_best << endl;
        }
    }

    return 0;
}
*/