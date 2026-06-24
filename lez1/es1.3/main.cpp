#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include "random.h"

using namespace std;

// =========================================================================
// Funzione per il calcolo dell'errore statistico (Data Blocking)
// =========================================================================
double error(double sum_prog, double su2_prog, int n) {
    if (n == 0) {
        return 0.0;
    } else {
        return sqrt((su2_prog - pow(sum_prog, 2)) / n);
    }
}

int main() {

    // =========================================================================
    // 1. INIZIALIZZAZIONE DEL GENERATORE RANNYU
    // =========================================================================
    Random rnd;
    int seed[4];
    int p1, p2;

    ifstream Primes("Primes");
    if (Primes.is_open()) {
        Primes >> p1 >> p2;
    } else {
        cerr << "ERRORE: Impossibile aprire il file Primes" << endl;
        return -1;
    }
    Primes.close();

    ifstream input("seed.in");
    string property;
    if (input.is_open()) {
        while (!input.eof()) {
            input >> property;
            if (property == "RANDOMSEED") {
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd.SetRandom(seed, p1, p2);
            }
        }
        input.close();
    } else {
        cerr << "ERRORE: Impossibile aprire il file seed.in" << endl;
        return -1;
    }

    // =========================================================================
    // 2. PARAMETRI DELLA SIMULAZIONE (L'esperimento di Buffon)
    // =========================================================================
    double L_ago = 0.8;         // Lunghezza dell'ago
    double d_linee = 1.0;       // Distanza tra le linee sul pavimento
    // Nota fisica: L_ago deve essere rigorosamente minore o uguale a d_linee!

    int M = 1000000;            // Numero totale di lanci (1 milione)
    int N = 100;                // Numero di blocchi
    int L = M / N;              // Lanci per singolo blocco (10.000)

    // Vettori per il calcolo del Data Blocking
    vector<double> ave_pi(N, 0.0);
    vector<double> av2_pi(N, 0.0);
    vector<double> sum_prog(N, 0.0);
    vector<double> su2_prog(N, 0.0);
    vector<double> err_prog(N, 0.0);

    cout << "Inizio simulazione Esperimento di Buffon (" << M << " lanci)..." << endl;

    // =========================================================================
    // 3. ESECUZIONE DEI LANCI E METODO A BLOCCHI
    // =========================================================================
    for (int i = 0; i < N; i++) {
        int N_hit = 0; // Azzera il contatore degli hit per ogni nuovo blocco

        for (int j = 0; j < L; j++) {
            // A. Estrazione della distanza del centro dell'ago dalla linea più vicina
            double y_centro = rnd.Rannyu(0.0, d_linee / 2.0); //data la simmetria del problema estraggo tra 0 e 1/2

            // B. Generazione dell'orientamento casuale con Metodo Accept-Reject
            double x_circ, y_circ, r2;
            do {
                x_circ = rnd.Rannyu(); // x in [0, 1)
                y_circ = rnd.Rannyu(); // y in [0, 1)
                r2 = pow(x_circ, 2) + pow(y_circ, 2);
            } while (r2 > 1.0 || r2 == 0.0); // Scartiamo i punti fuori dal cerchio (o l'origine esatta)

            // C. Calcolo del seno dell'angolo tramite le coordinate accettate
            double sin_theta = y_circ / sqrt(r2);

            // D. Controllo intersezione (Hit)
            if ((L_ago / 2.0) * sin_theta >= y_centro) {
                N_hit++;
            }
        }

        // --- CONTROLLO DI SICUREZZA (Fail-Fast) ---
        if (N_hit == 0) {
            cerr << "\nERRORE FATALE: Zero intersezioni nel blocco " << i + 1 << "!" << endl;
            cerr << "Impossibile calcolare Pi Greco (divisione per zero)." << endl;
            return -1;
        }

        // Calcolo della stima di Pi Greco per questo singolo blocco
        ave_pi[i] = (2.0 * L_ago * L) / (static_cast<double>(N_hit) * d_linee); //static_cast per evitare divisioni intere (buona pratica)
        av2_pi[i] = pow(ave_pi[i], 2);
    }

    // =========================================================================
    // 4. CALCOLO PROGRESSIVO E SCRITTURA SU FILE
    // =========================================================================
    ofstream out_file("risultati_pi.dat");
    if (out_file.is_open()) {
        out_file << "Lanci\tPi_Stima\tErrore\n";

        double sum = 0.0;
        double su2 = 0.0;

        for (int i = 0; i < N; i++) {
            sum += ave_pi[i];
            su2 += av2_pi[i];

            sum_prog[i] = sum / (i + 1); // Media cumulativa di Pi
            su2_prog[i] = su2 / (i + 1); // Media cumulativa dei quadrati
            
            err_prog[i] = error(sum_prog[i], su2_prog[i], i); // Incertezza statistica

            int lanci_attuali = (i + 1) * L;
            
            // Scriviamo su file: #Lanci | Stima di Pi | Errore
            out_file << lanci_attuali << "\t" 
                     << sum_prog[i] << "\t" 
                     << err_prog[i] << endl;
        }
        out_file.close();
        cout << "Simulazione completata con successo. Risultati salvati in 'risultati_pi.dat'." << endl;
    } else {
        cerr << "ERRORE: Impossibile creare il file di output." << endl;
    }

    rnd.SaveSeed();
    return 0;
}