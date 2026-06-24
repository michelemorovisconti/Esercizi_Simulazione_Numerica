#include <iostream>
#include <fstream>
#include <string>
#include "random.h"

using namespace std;
 
int main (int argc, char *argv[]){

    // =========================================================================
    // 1. INIZIALIZZAZIONE DEL GENERATORE RANNYU
    // =========================================================================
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

    // =========================================================================
    // 2. PARAMETRI DELLA SIMULAZIONE
    // =========================================================================
    int n_realizations = 10000;      // Numero di realizzazioni (volte in cui calcoliamo S_N)
    int N_values[4] = {1, 2, 10, 100}; // I diversi valori di N richiesti dall'esercizio

    // Apriamo tre file separati, uno per ogni tipo di dado
    ofstream out_std("risultati_unif.dat");
    ofstream out_exp("risultati_exp.dat");
    ofstream out_lor("risultati_lor.dat");

    if(!out_std.is_open() || !out_exp.is_open() || !out_lor.is_open()) {
        cerr << "ERRORE: Impossibile creare i file di output." << endl;
        return -1;
    }

    // =========================================================================
    // 3. ESECUZIONE DEI LANCI E CALCOLO DELLE MEDIE (S_N)
    // =========================================================================
    cout << "Inizio generazione dati per il Teorema del Limite Centrale..." << endl;

    // Ciclo esterno: le 10.000 realizzazioni
    for(int i=0; i<n_realizations; i++){
        
        // Ciclo sui 4 casi di N (1, 2, 10, 100)
        for(int k=0; k<4; k++){
            int N = N_values[k];
            
            double sum_std = 0.0;
            double sum_exp = 0.0;
            double sum_lor = 0.0;

            // Lanciamo il dado N volte e accumuliamo la somma
            for(int j=0; j<N; j++){
                sum_std += rnd.Rannyu();                // Dado standard uniforme in [0,1)
                sum_exp += rnd.Exp(1.0);                // Dado esponenziale con lambda = 1.0
                sum_lor += rnd.Lorentz(0.0, 1.0);       // Dado lorentziano con mu = 0.0, gamma = 1.0
            }

            // Calcoliamo la media S_N (somma diviso N) e la scriviamo sul file
            // Usiamo \t (tab) per separare le 4 colonne in modo ordinato
            out_std << sum_std / N << "\t";
            out_exp << sum_exp / N << "\t";
            out_lor << sum_lor / N << "\t";
        }
        
        // Finiti i 4 valori di N per questa riga, andiamo a capo
        out_std << endl;
        out_exp << endl;
        out_lor << endl;
    }

    out_std.close();
    out_exp.close();
    out_lor.close();

    cout << "Generazione completata! Creati i 3 file .dat." << endl;

   rnd.SaveSeed();
   return 0;
}
