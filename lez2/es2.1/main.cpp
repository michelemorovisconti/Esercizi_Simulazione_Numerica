/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <vector>
#include <iomanip>
#include "random.h"

using namespace std;

// =========================================================================
// FUNZIONI MATEMATICHE
// =========================================================================

// Funzione per il calcolo dell'incertezza statistica (deviazione standard della media)
double error(double sum_prog, double su2_prog, int n) {
    if (n == 0) {
        return 0; // Il primo blocco non ha incertezza (n=0)
    } else {
        return sqrt((su2_prog - pow(sum_prog, 2)) / n);
    }
}

// La funzione integranda originale f(x)
double f(double x) {
    return (M_PI / 2.0) * cos((M_PI * x) / 2.0);
}

// La distribuzione di probabilità d(x) per l'Importance Sampling
double d(double x) {
    return 2.0 * (1.0 - x);
}

// =========================================================================
// MAIN PROGRAM
// =========================================================================

int main (int argc, char *argv[]){

    // 1. INIZIALIZZAZIONE DEL GENERATORE DI NUMERI CASUALI
    Random rnd;
    int seed[4];
    int p1, p2;
    ifstream Primes("Primes");
    if (Primes.is_open()){
        Primes >> p1 >> p2 ;
    } else cerr << "PROBLEM: Unable to open Primes" << endl;
    Primes.close();

    ifstream input("seed.in");
    string property;
    if (input.is_open()){
        while ( !input.eof() ){
            input >> property;
            if( property == "RANDOMSEED" ){
                input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
                rnd.SetRandom(seed,p1,p2);
            }
        }
        input.close();
    } else cerr << "PROBLEM: Unable to open seed.in" << endl;


    // 2. PARAMETRI DELLA SIMULAZIONE MONTE CARLO (DATA BLOCKING)
    int M = 100000;   // Numero totale di lanci (throws)
    int N = 100;      // Numero di blocchi
    int L = M / N;    // Numero di lanci per ogni blocco (1000)

    // Vettori per memorizzare le stime del SINGOLO blocco
    vector<double> ave_unif(N, 0.0); // Medie per il campionamento uniforme
    vector<double> ave_imp(N, 0.0);  // Medie per l'importance sampling

    // 3. ESECUZIONE DEL METODO A BLOCCHI (Calcolo delle medie di blocco)
    cout << "Avvio calcolo dell'integrale..." << endl;

    for (int i = 0; i < N; i++) {
        double sum_unif = 0.0;
        double sum_imp = 0.0;

        for (int j = 0; j < L; j++) {
            // -- METODO 1: CAMPIONAMENTO UNIFORME --
            double x_u = rnd.Rannyu(); // x estratto uniformemente in [0,1)
            sum_unif += f(x_u);        // Sommiamo f(x)

            // -- METODO 2: IMPORTANCE SAMPLING --
            /* * PERCHE d(x) = 2(1-x)?
             * Lo sviluppo di Taylor dell'integranda f(x) vicino a x=1 è una retta decrescente.
             * Approssimiamo quindi f(x) con la retta y = 1 - x.
             * Per farla diventare una distribuzione di probabilità d(x) valida, l'integrale 
             * tra 0 e 1 deve fare 1. Risolvendo l'integrale si trova la costante di 
             * normalizzazione pari a 2. Da cui: d(x) = 2(1-x).
             * * COME ESTRAIAMO x DA QUESTA d(x)?
             * Usiamo il Metodo dell'Inversione della Cumulativa:
             * 1) Calcoliamo la cumulativa: F(x) = \int_0^x 2(1-t)dt = 2x - x^2
             * 2) Uguagliamo a un numero casuale uniforme r: 2x - x^2 = r
             * 3) Invertiamo l'equazione di 2° grado ottenendo x: x = 1 - sqrt(1 - r)
             * (Nota: essendo r uniforme in [0,1), anche (1-r) lo è quindi potrei usare x = 1 - sqrt(r), ma usiamo la formula rigorosa).
             */
            double r = rnd.Rannyu(); 
            double x_i = 1.0 - sqrt(1.0 - r); 
            
            // La nuova quantità da mediare è g(x) = f(x) / d(x)
            sum_imp += f(x_i) / d(x_i);
        }

        // Salviamo la stima dell'integrale per il blocco i-esimo
        ave_unif[i] = sum_unif / L;
        ave_imp[i]  = sum_imp / L;
    }


    // 4. CALCOLO PROGRESSIVO E SCRITTURA SU FILE
    ofstream out_file("integral_results.dat");
    if (out_file.is_open()) {
        // Intestazione del file
        out_file << "Blocco\tLanci_Totali\tStima_Unif\tErrore_Unif\tStima_Imp\tErrore_Imp\n";

        // Variabili per l'accumulo
        double prog_unif = 0.0, prog2_unif = 0.0;
        double prog_imp = 0.0,  prog2_imp = 0.0;

        for (int i = 0; i < N; i++) {
            // Aggiorno le somme cumulative (Aggiungo il blocco 'i' al totale precedente)
            prog_unif  += ave_unif[i];
            prog2_unif += pow(ave_unif[i], 2);

            prog_imp   += ave_imp[i];
            prog2_imp  += pow(ave_imp[i], 2);

            // Calcolo medie progressive attuali dividendo per il numero di blocchi (i+1)
            double current_prog_unif  = prog_unif / (i + 1);
            double current_prog2_unif = prog2_unif / (i + 1);
            double err_unif = error(current_prog_unif, current_prog2_unif, i);

            double current_prog_imp   = prog_imp / (i + 1);
            double current_prog2_imp  = prog2_imp / (i + 1);
            double err_imp  = error(current_prog_imp, current_prog2_imp, i);

            // Scrittura su file formattata
            out_file << i + 1 << "\t" 
                     << (i + 1) * L << "\t" 
                     << fixed << setprecision(6) 
                     << current_prog_unif << "\t" << err_unif << "\t"
                     << current_prog_imp << "\t" << err_imp << "\n";
        }
        out_file.close();
        cout << "Dati salvati con successo in 'integral_results.dat'." << endl;
    } else {
        cerr << "ERRORE: Impossibile aprire il file di output." << endl;
    }

    rnd.SaveSeed();
    return 0;
}