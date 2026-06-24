#include "TSP.h"
#include <numeric>
#include <algorithm>
#include <set>
#include <iostream>

// ==========================================
// INDIVIDUAL IMPLEMENTATION
// ==========================================

Individual::Individual() : fitness(0.0), origin_rank(-1) {}

Individual::Individual(int n_cities) : fitness(0.0), origin_rank(-1) {
    path.resize(n_cities);
    std::iota(path.begin(), path.end(), 0); // Riempie con 0, 1, 2, ..., N-1
}

Individual::Individual(const std::vector<int>& p) : path(p), fitness(0.0), origin_rank(-1) {}

void Individual::Check() const {
    if (path.empty()) return;
    
    // 1. La prima città deve essere fissa a 0
    if (path[0] != 0) {
        throw std::runtime_error("Errore: La prima città del percorso non è 0.");
    }
    
    // 2. Nessun duplicato e tutte le città visitate
    std::vector<int> sorted_path = path;
    std::sort(sorted_path.begin(), sorted_path.end());
    for (size_t i = 0; i < sorted_path.size(); ++i) {
        if (sorted_path[i] != static_cast<int>(i)) {
            throw std::runtime_error("Errore: Il percorso non visita ogni città esattamente una volta.");
        }
    }
}

void Population::SetInitialOrigin(int rank) {
    for (auto& ind : pop) {
        ind.origin_rank = rank;
    }
}

void Individual::MeasureFitness(const std::vector<std::vector<double>>& dist_matrix) {
    fitness = 0.0;
    int n = path.size();
    for (int i = 0; i < n; ++i) {
        int city_a = path[i];
        int city_b = path[(i + 1) % n]; // Chiusura dell'anello
        fitness += dist_matrix[city_a][city_b]; // L(1)
    }
}

void Individual::MutateSwap(std::mt19937& rng) {
    std::uniform_int_distribution<int> dist(1, path.size() - 1);
    int i = dist(rng);
    int j = dist(rng);
    std::swap(path[i], path[j]);
}

void Individual::MutateShift(std::mt19937& rng) {
    int n = path.size();
    std::uniform_int_distribution<int> dist_start(1, n - 2);
    int start = dist_start(rng);
    
    std::uniform_int_distribution<int> dist_len(1, n - start - 1);
    int m = dist_len(rng);
    
    std::uniform_int_distribution<int> dist_shift(1, n - start - m);
    int shift = dist_shift(rng);
    
    // std::rotate esegue lo shift di blocchi in modo efficiente
    std::rotate(path.begin() + start, path.begin() + start + m, path.begin() + start + m + shift);
}

void Individual::MutateInversion(std::mt19937& rng) {
    int n = path.size();
    std::uniform_int_distribution<int> dist(1, n - 1);
    int i = dist(rng);
    int j = dist(rng);
    if (i > j) std::swap(i, j);
    
    std::reverse(path.begin() + i, path.begin() + j + 1);
}

void Individual::MutatePermutation(std::mt19937& rng) {
    int n = path.size();
    std::uniform_int_distribution<int> dist_m(1, (n - 1) / 2);
    int m = dist_m(rng);
    
    std::uniform_int_distribution<int> dist_start1(1, n - 2 * m);
    int start1 = dist_start1(rng);
    
    std::uniform_int_distribution<int> dist_start2(start1 + m, n - m);
    int start2 = dist_start2(rng);
    
    std::swap_ranges(path.begin() + start1, path.begin() + start1 + m, path.begin() + start2);
}


// ==========================================
// POPULATION IMPLEMENTATION
// ==========================================

Population::Population(int size, int cities, const std::vector<std::vector<double>>& distances, unsigned int seed) 
    : pop_size(size), n_cities(cities), dist_matrix(distances) {
    
    rng.seed(seed);
    Individual base_ind(n_cities);
    
    for (int i = 0; i < pop_size; ++i) {
        Individual ind = base_ind;
        // Mescola tutto tranne la prima città
        std::shuffle(ind.path.begin() + 1, ind.path.end(), rng);
        ind.Check();
        ind.MeasureFitness(dist_matrix);
        pop.push_back(ind);
    }
    Sort();
}

void Population::Sort() {
    std::sort(pop.begin(), pop.end(), [](const Individual& a, const Individual& b) {
        return a.fitness < b.fitness;
    });
}

Individual Population::TournamentSelection(int k) {
    std::uniform_int_distribution<int> dist(0, pop_size - 1);
    int best_idx = dist(rng);
    for (int i = 1; i < k; ++i) {
        int idx = dist(rng);
        if (pop[idx].fitness < pop[best_idx].fitness) {
            best_idx = idx;
        }
    }
    return pop[best_idx];
}

Individual Population::TrueStochasticTournament(int k, double p) {
    std::vector<Individual> current_round;
    current_round.reserve(k);
    std::uniform_int_distribution<int> dist_idx(0, pop_size - 1);
    
    // 1. Estrazione dei partecipanti iniziali per comporre il tabellone
    for (int i = 0; i < k; ++i) {
        current_round.push_back(pop[dist_idx(rng)]);
    }

    // 2. Svolgimento del torneo a eliminazione diretta
    while (current_round.size() > 1) {
        std::vector<Individual> next_round;
        next_round.reserve(current_round.size() / 2 + 1);

        // Scontri a coppie (i contro i+1)
        for (size_t i = 0; i < current_round.size(); i += 2) {
            
            // Se c'è un numero dispari di partecipanti, l'ultimo passa automaticamente il turno
            if (i + 1 >= current_round.size()) {
                next_round.push_back(current_round[i]);
                break;
            }

            Individual& indA = current_round[i];
            Individual& indB = current_round[i+1];

            // Calcolo dell'inverso dei costi ELEVATO a p per i due sfidanti
            double weight_A = std::pow(1.0 / indA.fitness, p);
            double weight_B = std::pow(1.0 / indB.fitness, p);
            double total_weight = weight_A + weight_B;

            // Estrazione probabilistica per il duello
            std::uniform_real_distribution<double> dist_duel(0.0, total_weight);
            double r = dist_duel(rng);

            // Determina il vincitore
            if (r <= weight_A) {
                next_round.push_back(indA); // Vince A
            } else {
                next_round.push_back(indB); // Vince B
            }
        }
        
        // Il turno successivo diventa il round corrente
        current_round = std::move(next_round);
    }

    return current_round[0];
}

std::pair<Individual, Individual> Population::CrossoverOX1(const Individual& p1, const Individual& p2) {
    std::uniform_int_distribution<int> dist(1, n_cities - 1);
    int cut1 = dist(rng);
    int cut2 = dist(rng);
    if (cut1 > cut2) std::swap(cut1, cut2);

    auto make_child = [&](const std::vector<int>& parentA, const std::vector<int>& parentB, int origin) {
        std::vector<int> child_path(n_cities, -1);
        child_path[0] = 0; // Vincolo fissa prima città
        
        // 1. Copia la sezione interna dal Genitore A
        for (int i = cut1; i <= cut2; ++i) {
            child_path[i] = parentA[i];
        }
        
        // 2. Riempi i rimanenti con l'ordine in cui compaiono nel Genitore B
        int current_pos = (cut2 + 1) % n_cities;
        if (current_pos == 0) current_pos = 1;

        for (int i = 1; i <= n_cities; ++i) {
            int candidate = parentB[(cut2 + i) % n_cities];
            if (candidate == 0) continue;
            
            // Verifica se il candidato è già nel figlio
            if (std::find(child_path.begin() + cut1, child_path.begin() + cut2 + 1, candidate) == child_path.begin() + cut2 + 1) {
                child_path[current_pos] = candidate;
                current_pos = (current_pos + 1) % n_cities;
                if (current_pos == 0) current_pos = 1;
            }
        }
        Individual child(child_path);
        child.origin_rank = origin; // EREDITARIETÀ
        return child;
    };

    // Il figlio 1 eredita l'origine dal genitore 1, il figlio 2 dal genitore 2
    return {make_child(p1.path, p2.path, p1.origin_rank), make_child(p2.path, p1.path, p2.origin_rank)};
}

void Population::Evolve(double p_crossover, double p_mutation) {
    std::vector<Individual> new_pop;
    new_pop.reserve(pop_size);

    // Elitismo: salva il miglior individuo della generazione precedente
    new_pop.push_back(pop[0]);

    std::uniform_real_distribution<double> prob(0.0, 1.0);
    // Distribuzione pesata per le mutazioni (Inversione ha il peso maggiore)
    std::discrete_distribution<int> mut_dist({10, 10, 60, 20}); // Swap, Shift, Inversion, Permutation

    while (new_pop.size() < (size_t)pop_size) {
        // Selezione tramite Tabellone a Eliminazione Diretta (partecipanti, pressione)
        Individual p1 = TrueStochasticTournament(64, 1.0);
        Individual p2 = TrueStochasticTournament(64, 1.0);
        
        Individual child1, child2;

        // Crossover
        if (prob(rng) < p_crossover) {
            auto children = CrossoverOX1(p1, p2);
            child1 = children.first;
            child2 = children.second;
        } else {
            child1 = p1;
            child2 = p2;
        }

        // Mutazioni Figlio 1
        if (prob(rng) < p_mutation) {
            int m_type = mut_dist(rng);
            if (m_type == 0) child1.MutateSwap(rng);
            else if (m_type == 1) child1.MutateShift(rng);
            else if (m_type == 2) child1.MutateInversion(rng);
            else child1.MutatePermutation(rng);
        }

        // Mutazioni Figlio 2
        if (prob(rng) < p_mutation) {
            int m_type = mut_dist(rng);
            if (m_type == 0) child2.MutateSwap(rng);
            else if (m_type == 1) child2.MutateShift(rng);
            else if (m_type == 2) child2.MutateInversion(rng);
            else child2.MutatePermutation(rng);
        }

        // Check di sanità post-operatori
        child1.Check();
        child2.Check();
        
        child1.MeasureFitness(dist_matrix);
        child2.MeasureFitness(dist_matrix);

        new_pop.push_back(child1);
        if (new_pop.size() < (size_t)pop_size) {
            new_pop.push_back(child2);
        }
    }

    pop = std::move(new_pop);
    Sort();
}

Individual Population::GetBest() const {
    return pop[0];
}

double Population::GetBestHalfAverage() const {
    double sum = 0.0;
    int half = pop_size / 2;
    for (int i = 0; i < half; ++i) {
        sum += pop[i].fitness;
    }
    return sum / half;
}

void Population::ReplaceWorst(const std::vector<int>& new_path, int origin) {
    Individual immigrant(new_path);
    immigrant.origin_rank = origin; // Il nuovo immigrato mantiene la sua origine
    // Controllo di validità per sicurezza
    immigrant.Check(); 
    // Calcolo della fitness dell'immigrato
    immigrant.MeasureFitness(dist_matrix); 
    
    // Sostituisce l'ultimo elemento (il peggiore, dato che la popolazione è ordinata)
    pop.back() = immigrant;
    
    // Riordina la popolazione per piazzare l'immigrato nella giusta posizione
    Sort(); 
}