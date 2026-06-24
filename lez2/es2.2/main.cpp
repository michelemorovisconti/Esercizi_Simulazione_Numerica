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
// CLASSE WALKER
// =========================================================================
class Walker {
private:
    double m_x, m_y, m_z; // Coordinate attuali

public:
    // Costruttore: inizializza all'origine
    Walker() : m_x(0.0), m_y(0.0), m_z(0.0) {}

    // Riporta il camminatore nell'origine
    void Reset() {
        m_x = 0.0;
        m_y = 0.0;
        m_z = 0.0;
    }

    // Passo discreto sul reticolo cubico
    void StepLattice(Random& rnd, double a) {
        double r_axis = rnd.Rannyu(); // Dado per l'asse
        double r_dir = rnd.Rannyu();  // Dado per il verso

        double dir = (r_dir < 0.5) ? -1.0 : 1.0;

        if (r_axis < 1.0/3.0) {
            m_x += a * dir;
        } else if (r_axis < 2.0/3.0) {
            m_y += a * dir;
        } else {
            m_z += a * dir;
        }
    }

    // Passo nel continuo (Campionamento uniforme angolo solido) VEDI SIMNUMLEZ2
    void StepContinuum(Random& rnd, double a) {
        // Estrazione uniforme di z in [-1, 1] e phi in [0, 2pi)
        double z = rnd.Rannyu(-1.0, 1.0);
        double phi = rnd.Rannyu(0.0, 2.0 * M_PI);
        
        // Calcolo di sin(theta) usando l'identità trigonometrica
        double sin_theta = sqrt(max(0.0, 1.0 - z*z));

        // Aggiornamento coordinate in base alle coordinate sferiche
        m_x += a * sin_theta * cos(phi);
        m_y += a * sin_theta * sin(phi);
        m_z += a * z;
    }

    // Ritorna la distanza al quadrato dall'origine (|r|^2)
    double GetDistanceSquared() const {
        return m_x * m_x + m_y * m_y + m_z * m_z;
    }
};

// =========================================================================
// FUNZIONI MATEMATICHE 
// =========================================================================
// Funzione per il calcolo dell'errore (incertezza della media)
double error(double mean, double mean2, int n) {
    if (n == 0) return 0.0;
    // Uso max per evitare radici di numeri negativi dovuti a precisione di macchina
    return sqrt(max(0.0, (mean2 - mean * mean) / n)); 
}

// =========================================================================
// MAIN PROGRAM
// =========================================================================
int main (int argc, char *argv[]){

    // 1. INIZIALIZZAZIONE RANDOM GENERATOR 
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


    // 2. PARAMETRI DELLA SIMULAZIONE
    int M = 10000;      // Numero totale di Random Walks
    int N = 100;        // Numero di blocchi
    int L = M / N;      // Cammini per ogni blocco (100)
    int steps = 100;    // Passi per ogni singolo cammino
    double a = 1.0;     // Lunghezza del passo

    // Vettori che accumulano i valori PROGRESSIVI DEI BLOCCHI (per il calcolo finale)
    // Hanno dimensione (steps + 1) per includere lo step 0.
    vector<double> prog_rms_lat(steps + 1, 0.0);
    vector<double> prog2_rms_lat(steps + 1, 0.0);
    
    vector<double> prog_rms_cont(steps + 1, 0.0);
    vector<double> prog2_rms_cont(steps + 1, 0.0);

    // 3. ESECUZIONE DEL DATA BLOCKING 
    cout << "Avvio simulazione Random Walk 3D..." << endl;

    // Ciclo sui blocchi
    for (int i = 0; i < N; i++) {
        
        // Accumulatori per le distanze QUADRATE all'interno del singolo blocco
        vector<double> sum_r2_lat(steps + 1, 0.0);
        vector<double> sum_r2_cont(steps + 1, 0.0);

        // Ciclo sui cammini assegnati a questo blocco
        for (int j = 0; j < L; j++) {
            Walker w_lat;   // Parte dall'origine
            Walker w_cont;  // Parte dall'origine

            // Passo 0: distanza nulla
            sum_r2_lat[0] += w_lat.GetDistanceSquared();
            sum_r2_cont[0] += w_cont.GetDistanceSquared();

            // Svolgimento dei 100 passi per i due camminatori
            for (int k = 1; k <= steps; k++) {
                w_lat.StepLattice(rnd, a);
                w_cont.StepContinuum(rnd, a);

                sum_r2_lat[k] += w_lat.GetDistanceSquared();
                sum_r2_cont[k] += w_cont.GetDistanceSquared();
            }
        }

        // Chiusura del blocco i: 
        // calcoliamo la media di |r|^2, estraiamo la radice (RMS) e l'aggiungiamo al progressivo
        for (int k = 0; k <= steps; k++) {
            // Media di r^2 nel blocco
            double avg_r2_lat = sum_r2_lat[k] / L;
            double avg_r2_cont = sum_r2_cont[k] / L;

            // Radice quadratica media (Root Mean Square) -> "La nostra misura"
            double rms_lat = sqrt(avg_r2_lat);
            double rms_cont = sqrt(avg_r2_cont);

            // Accumulo per la media sui blocchi (e per l'errore finale)
            prog_rms_lat[k] += rms_lat;
            prog2_rms_lat[k] += rms_lat * rms_lat;

            prog_rms_cont[k] += rms_cont;
            prog2_rms_cont[k] += rms_cont * rms_cont;
        }
    }

    // 4. CALCOLO MEDIE FINALI E SCRITTURA SU FILE
    ofstream out_file("rw_results.dat");
    if (out_file.is_open()) {
        out_file << "Step\tRMS_Lattice\tErr_Lattice\tRMS_Continuum\tErr_Continuum\n";

        // Iteriamo su ogni step k da 0 a 100
        for (int k = 0; k <= steps; k++) {
            // Media finale sui blocchi N
            double final_rms_lat  = prog_rms_lat[k] / N;
            double final_rms2_lat = prog2_rms_lat[k] / N;
            double err_lat = error(final_rms_lat, final_rms2_lat, N - 1); // Divido per N-1 come da formula dell'errore statistico

            double final_rms_cont  = prog_rms_cont[k] / N;
            double final_rms2_cont = prog2_rms_cont[k] / N;
            double err_cont = error(final_rms_cont, final_rms2_cont, N - 1);

            out_file << k << "\t" 
                     << fixed << setprecision(6) 
                     << final_rms_lat << "\t" << err_lat << "\t"
                     << final_rms_cont << "\t" << err_cont << "\n";
        }
        out_file.close();
        cout << "Dati salvati con successo in 'rw_results.dat'." << endl;
    } else {
        cerr << "ERRORE: Impossibile aprire il file di output." << endl;
    }

    rnd.SaveSeed();
    return 0;
}