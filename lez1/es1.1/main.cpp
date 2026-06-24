#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include "random.h"

using namespace std;

// Funzione per il calcolo dell'errore statistico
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
    // 2. IMPOSTAZIONE VARIABILI PER IL DATA BLOCKING (MEDIA E VARIANZA)
    // =========================================================================
    int M = 100000;             // Numero totale di lanci
    int N = 100;                // Numero di blocchi
    int L = M / N;              // Numero di lanci per ogni blocco

    // Vettori per la stima della MEDIA (r)
    vector<double> ave_mean(N, 0.0);
    vector<double> av2_mean(N, 0.0);
    vector<double> sum_prog_mean(N, 0.0);
    vector<double> su2_prog_mean(N, 0.0);
    vector<double> err_prog_mean(N, 0.0);

    // Vettori per la stima della VARIANZA (r - 0.5)^2
    vector<double> ave_var(N, 0.0);
    vector<double> av2_var(N, 0.0);
    vector<double> sum_prog_var(N, 0.0);
    vector<double> su2_prog_var(N, 0.0);
    vector<double> err_prog_var(N, 0.0);

    // =========================================================================
    // 3. ESECUZIONE DEL METODO A BLOCCHI
    // =========================================================================
    // Primo ciclo: calcolo delle medie per i singoli blocchi
    for (int i = 0; i < N; i++) {
        double sum_m = 0.0;
        double sum_v = 0.0;
        
        for (int j = 0; j < L; j++) {
            double r = rnd.Rannyu(); // Estraiamo il numero casuale UNA SOLA VOLTA!
            
            sum_m += r;                  // Accumula per la media
            sum_v += pow(r - 0.5, 2);    // Accumula per la varianza
        }
        
        ave_mean[i] = sum_m / L;             
        av2_mean[i] = pow(ave_mean[i], 2);   
        
        ave_var[i]  = sum_v / L;             
        av2_var[i]  = pow(ave_var[i], 2);    
    }

    // Secondo ciclo: calcolo progressivo ed errori
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < i + 1; j++) {
            sum_prog_mean[i] += ave_mean[j];
            su2_prog_mean[i] += av2_mean[j];
            
            sum_prog_var[i]  += ave_var[j];
            su2_prog_var[i]  += av2_var[j];
        }
        
        sum_prog_mean[i] /= (i + 1); 
        su2_prog_mean[i] /= (i + 1); 
        err_prog_mean[i] = error(sum_prog_mean[i], su2_prog_mean[i], i); 
        
        sum_prog_var[i]  /= (i + 1); 
        su2_prog_var[i]  /= (i + 1); 
        err_prog_var[i]  = error(sum_prog_var[i], su2_prog_var[i], i); 
    }

    // =========================================================================
    // 4. SCRITTURA DEI RISULTATI SU DUE FILE SEPARATI
    // =========================================================================
    // File 1: Risultati per la Media
    ofstream out_mean("risultati_media.dat");
    if (out_mean.is_open()) {
        out_mean << "Lanci\tMedia_Meno_Mezzo\tErrore\n";
        for (int i = 0; i < N; i++) {
            out_mean << (i + 1) * L << "\t" << sum_prog_mean[i] - 0.5 << "\t" << err_prog_mean[i] << endl;
        }
        out_mean.close();
    } else { cerr << "ERRORE file media." << endl; }

    // File 2: Risultati per la Varianza
    ofstream out_var("risultati_varianza.dat");
    if (out_var.is_open()) {
        out_var << "Lanci\tVarianza_Meno_Dodicesimo\tErrore\n";
        for (int i = 0; i < N; i++) {
            // Sottraiamo 1/12 (il valore teorico atteso) per centrare il grafico sullo zero
            out_var << (i + 1) * L << "\t" << sum_prog_var[i] - (1.0/12.0) << "\t" << err_prog_var[i] << endl;
        }
        out_var.close();
    } else { cerr << "ERRORE file varianza." << endl; }

    cout << "Simulazione completata. Generati 'risultati_media.dat' e 'risultati_varianza.dat'." << endl;
    
    // =========================================================================
    // 5. TEST DEL CHI-QUADRO 
    // =========================================================================
    int M_chi = 100;          // Numero di sotto-intervalli 
    int n_throws = 10000;     // Numero di lanci per un singolo test
    int n_tests = 100;        // Quante volte ripetiamo l'intero test
    double expected = (double)n_throws / M_chi; // Valore atteso (10000 / 100 = 100)

    ofstream out_chi("risultati_chi2.dat");
    if (out_chi.is_open()) {
        out_chi << "Test\tChi_Quadro\n";
        
        // Ciclo esterno: ripetiamo il test 100 volte
        for (int i = 0; i < n_tests; i++) {
            
            // Creiamo i 100 sotto-intervalli e li azzeriamo tutti.
            // Creandolo dentro il ciclo for ad ogni nuovo test si riparte da zero
            vector<int> cassetti(M_chi, 0); 
            
            // Ciclo interno: i 10.000 lanci del singolo test
            for (int j = 0; j < n_throws; j++) {
                double r = rnd.Rannyu();
                
                // r è compreso tra [0,1), moltiplicato per 100 e troncato otteniamo l'indice desiderato 
                int indice = int(r * M_chi); 
                
                // se per errori di arrotondamento r fosse 1.0
                // l'indice sarebbe 100 (fuori dal vettore 0-99). Lo forziamo a 99.
                if (indice == M_chi) indice = M_chi - 1; 
                
                cassetti[indice]++; // Aggiungiamo una "pallina" nel cassetto giusto
            }
            
            // Calcolo finale del Chi-Quadro per questo blocco da 10.000
            double chi2 = 0.0;
            for (int k = 0; k < M_chi; k++) {
                chi2 += pow(cassetti[k] - expected, 2) / expected;
            }
            
            // Salviamo il numero del test (da 1 a 100) e il valore del chi-quadro
            out_chi << i + 1 << "\t" << chi2 << endl;
        }
        
        out_chi.close();
        cout << "Test del Chi-Quadro completato. Generato 'risultati_chi2.dat'." << endl;
    } else {
        cerr << "ERRORE: Impossibile creare il file per il chi-quadro." << endl;
    }

    rnd.SaveSeed();
    return 0;
}