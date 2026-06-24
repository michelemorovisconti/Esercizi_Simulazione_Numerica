#ifndef TSP_H
#define TSP_H

#include <vector>
#include <random>
#include <stdexcept>

// Classe che rappresenta il singolo percorso (cromosoma)
class Individual {
public:
    std::vector<int> path;
    double fitness;
    int origin_rank;

    // Costruttori
    Individual();
    Individual(int n_cities);
    Individual(const std::vector<int>& p);

    // Valuta la validità del percorso (vincoli del TSP)
    void Check() const;

    // Calcolo della funzione di costo L(1)
    void MeasureFitness(const std::vector<std::vector<double>>& dist_matrix);

    // Operatori di mutazione (non alterano mai la città in indice 0)
    void MutateSwap(std::mt19937& rng);
    void MutateShift(std::mt19937& rng);
    void MutateInversion(std::mt19937& rng);
    void MutatePermutation(std::mt19937& rng);
};

// Classe che gestisce l'evoluzione dell'algoritmo genetico
class Population {
private:
    std::vector<Individual> pop;
    int pop_size;
    int n_cities;
    std::vector<std::vector<double>> dist_matrix; // Matrice delle distanze precalcolata
    std::mt19937 rng; // Generatore di numeri casuali

    Individual TournamentSelection(int k);
    Individual TrueStochasticTournament(int k, double p);
    std::pair<Individual, Individual> CrossoverOX1(const Individual& p1, const Individual& p2);

public:
    // Costruttore: inizializza la popolazione casuale
    Population(int size, int cities, const std::vector<std::vector<double>>& distances, unsigned int seed);

    // Ordina la popolazione in base alla fitness crescente
    void Sort();

    // Esegue un singolo step generazionale
    void Evolve(double p_crossover, double p_mutation);

    // Restituisce il miglior individuo corrente
    Individual GetBest() const;
    
    // Restituisce la media della metà migliore della popolazione
    double GetBestHalfAverage() const;

    // Imposta il rank originario per tutta la popolazione a Gen 0
    void SetInitialOrigin(int rank);

    // Sostituisce l'individuo peggiore con un nuovo percorso importato e riordina
    void ReplaceWorst(const std::vector<int>& new_path, int origin);
};

#endif // TSP_H