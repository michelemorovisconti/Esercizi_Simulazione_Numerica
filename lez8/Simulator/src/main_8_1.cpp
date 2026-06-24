#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <iomanip>
#include "main_8_1.h"

using namespace std;

int main(int argc, char *argv[]) {
    // 1. Inizializzazione
    Input();

    // 2. Calibrazione automatica dello step size
    OptimizeStep();

    // 3. Fase di equilibrazione automatica
    Equilibrate();

    // Apertura del file per le posizioni
    ofstream PosOut("../output/positions_vmc.dat");

    // 4. Simulazione VMC (Data Blocking)
    for(int iblk=1; iblk <= nblk; iblk++) {
        Reset(iblk);
        for(int istep=1; istep <= nstep; istep++) {
            Move();
            Measure();
            // salva ogni 10 step per ridurre la correlazione e la dimensione del file.
            if(istep % 10 == 0) {
                PosOut << x << endl;
            }
        }
        Averages(iblk);
    }

    // PerformStatisticalAnalysis();

    // Chiusura del file delle posizioni
    PosOut.close();

    // Stampa del risultato finale a schermo
    cout << "---------------------------------------------------" << endl;
    cout << "Risultato finale VMC (dopo " << nblk << " blocchi):" << endl;
    cout << "Energia <H> = " << fixed << setprecision(6) << glob_av / double(nblk) 
         << " +/- " << err_H << endl;
    cout << "---------------------------------------------------" << endl;
    
    return 0;
}

void Input() {
    ifstream ReadInput, ReadSeed, ReadPrimes;
    string property;

    // Inizializzazione del generatore di numeri casuali (codice del prof)
    int p1, p2;
    ReadPrimes.open("../input/Primes");
    ReadPrimes >> p1 >> p2;
    ReadPrimes.close();

    int seed[4];
    ReadSeed.open("../input/seed.in");
    ReadSeed >> seed[0] >> seed[1] >> seed[2] >> seed[3];
    rnd.SetRandom(seed, p1, p2);
    ReadSeed.close();

    // Lettura dei parametri della simulazione
    ReadInput.open("../input/input.dat");
    if(!ReadInput.is_open()) {
        cerr << "ERRORE: Impossibile aprire ../input/input.dat" << endl;
        exit(-1);
    }

    // Lettura con identificazione della "property"
    while (ReadInput >> property) {
        if( property == "mu" ) {
            ReadInput >> mu;
        } else if( property == "sigma" ) {
            ReadInput >> sigma;
        } else if( property == "delta" ) {
            ReadInput >> delta;
        } else if( property == "x" ) {
            ReadInput >> x;
        } else if( property == "blk" ) {
            ReadInput >> nblk;
        } else if( property == "step" ) {
            ReadInput >> nstep;
        } else if( property == "step_eq" ) {
            ReadInput >> nstep_eq;
        } else {
            cerr << "ATTENZIONE: voce di input non riconosciuta (" << property << ")" << endl;
        }
    }
    ReadInput.close();

    cout << "Variational Monte Carlo 1D" << endl;
    cout << "Potenziale: V(x) = x^4 - 2.5*x^2" << endl;
    cout << "Parametri variazionali di partenza: mu = " << mu << ", sigma = " << sigma << endl;
    cout << "Posizione iniziale: x0 = " << x << endl;
    cout << "Blocchi: " << nblk << ", Step per blocco: " << nstep << endl;
    cout << "Step di equilibrazione: " << nstep_eq << endl << endl;
}

double Vpot(double x) {
    return pow(x, 4) - 2.5 * pow(x, 2);
}

double EvalPsi(double x, double mu, double sigma) {
    double psi_plus = exp(-pow(x - mu, 2) / (2.0 * pow(sigma, 2)));
    double psi_minus = exp(-pow(x + mu, 2) / (2.0 * pow(sigma, 2)));
    return psi_plus + psi_minus;
}

double LocalEnergy(double x, double mu, double sigma) {
    double s2 = sigma * sigma;
    double s4 = s2 * s2;
    double psi_plus = exp(-pow(x - mu, 2) / (2.0 * s2));
    double psi_minus = exp(-pow(x + mu, 2) / (2.0 * s2));
    
    double d2psi_plus = (pow(x - mu, 2) / s4 - 1.0 / s2) * psi_plus;
    double d2psi_minus = (pow(x + mu, 2) / s4 - 1.0 / s2) * psi_minus;
    
    double psi = psi_plus + psi_minus;
    double kin = -0.5 * (d2psi_plus + d2psi_minus) / psi; // Energia Cinetica
    
    return kin + Vpot(x);
}

void OptimizeStep() {
    cout << "Inizio calibrazione dello step size..." << endl;
    int opt_steps = 1000;
    for(int i=0; i<15; i++) { // Max 15 cicli di calibrazione
        accepted = 0;
        attempted = 0;
        for(int j=0; j<opt_steps; j++) Move();
        
        double acc_rate = accepted / attempted;
        if(acc_rate > 0.55) delta *= 1.1; // Se accetta troppo, allarga il passo
        if(acc_rate < 0.45) delta /= 1.1; // Se accetta poco, stringi il passo
        
        if(acc_rate >= 0.45 && acc_rate <= 0.55) break; // Calibrazione raggiunta
    }
    cout << "Calibrazione completata. Nuovo delta = " << delta << endl;
}

void Equilibrate() {
    cout << "Inizio fase di equilibrazione (" << nstep_eq << " steps)..." << endl;
    for(int i=0; i<nstep_eq; i++) {
        Move();
    }
    accepted = 0; // Azzera i contatori prima della misurazione vera e propria
    attempted = 0;
    cout << "Equilibrazione completata." << endl << endl;
}

void Move() {
    // Proposta di Metropolis con T(x_new | x_old) uniforme
    double x_new = x + delta * (rnd.Rannyu() - 0.5);
    
    // Probabilità p(x) = |Psi(x)|^2
    double p_old = pow(EvalPsi(x, mu, sigma), 2);
    double p_new = pow(EvalPsi(x_new, mu, sigma), 2);
    
    double A = min(1.0, p_new / p_old);
    
    if(rnd.Rannyu() <= A) {
        x = x_new;
        accepted++;
    }
    attempted++;
}

void Measure() {
    // Calcolo e accumulo dell'energia locale
    double eloc = LocalEnergy(x, mu, sigma);
    blk_av += eloc;
    blk_norm += 1.0;
}

void Reset(int iblk) {
    if(iblk == 1) {
        glob_av = 0;
        glob_av2 = 0;
    }
    blk_av = 0;
    blk_norm = 0;
}

void Averages(int iblk) {
    ofstream EnergyOut;
    EnergyOut.open("../output/energy_vmc.dat", ios::app);
    
    stima_H = blk_av / blk_norm;
    glob_av += stima_H;
    glob_av2 += stima_H * stima_H;
    err_H = Error(glob_av, glob_av2, iblk);
    
    EnergyOut << setw(12) << iblk 
              << setw(15) << stima_H 
              << setw(15) << glob_av / double(iblk) 
              << setw(15) << err_H << endl;
              
    EnergyOut.close();
}

double Error(double sum, double sum2, int iblk) {
    if(iblk == 1) return 0.0;
    else return sqrt(abs(sum2/(double)iblk - pow(sum/(double)iblk, 2)) / (double)(iblk-1));
}

void PerformStatisticalAnalysis() {
    cout << "Avvio simulazione per analisi statistica..." << endl;
    
    int M = 500000; // Mezzo milione di step per avere una statistica robusta
    vector<double> energies(M);

    // 1. Equilibrazione termica
    for(int i = 0; i < 2000; i++) Move();

    // 2. Produzione dati: salviamo l'energia misurata ad OGNI singolo step
    cout << "Campionamento delle energie istantanee..." << endl;
    for(int i = 0; i < M; i++) {
        Move();
        energies[i] = LocalEnergy(x, mu, sigma);
    }

    // --- CALCOLO AUTOCORRELAZIONE ---
    cout << "Calcolo della funzione di Autocorrelazione..." << endl;
    ofstream OutAuto("../output/autocorrelation.dat");
    int t_max = 500; // Distanza massima in step da analizzare
    
    // Calcolo media e varianza sull'intero campione
    double sumE = 0, sumE2 = 0;
    for(int i = 0; i < M; i++) {
        sumE += energies[i];
        sumE2 += energies[i] * energies[i];
    }
    double meanE = sumE / M;
    double varE = (sumE2 / M) - (meanE * meanE);

    for(int t = 0; t < t_max; t++) {
        double sum_prod = 0;
        int n_t = M - t;
        for(int i = 0; i < n_t; i++) {
            sum_prod += energies[i] * energies[i+t];
        }
        double auto_corr = ((sum_prod / n_t) - (meanE * meanE)) / varE;
        OutAuto << t << "\t" << auto_corr << endl;
    }
    OutAuto.close();

    // --- CALCOLO ERRORE STATISTICO VS BLOCKSIZE (L) ---
    cout << "Calcolo dell'andamento dell'errore statistico..." << endl;
    ofstream OutErr("../output/error_vs_L.dat");
    
    // Testiamo blocchi (L) lunghi da 10 a 5000 step
    for(int L = 10; L <= 5000; L += 10) {
        int N = M / L; // Numero di blocchi per questa specifica lunghezza L
        double sum_av = 0, sum_av2 = 0;

        for(int i = 0; i < N; i++) {
            double blk_sum = 0;
            for(int j = 0; j < L; j++) {
                blk_sum += energies[i*L + j];
            }
            double blk_av = blk_sum / L;
            sum_av += blk_av;
            sum_av2 += blk_av * blk_av;
        }

        double glob_av = sum_av / N;
        double glob_av2 = sum_av2 / N;
        // Errore statistico standard del data blocking
        double err = sqrt(abs(glob_av2 - glob_av*glob_av) / (N - 1.0));

        OutErr << L << "\t" << err << endl;
    }
    OutErr.close();

    // --- CALCOLO SENSIBILITA' VS NUMERO DI BLOCCHI (N) ---
    cout << "Calcolo dell'incertezza in funzione di N..." << endl;
    ofstream OutSens("../output/sensitivity_vs_N.dat");
    
    int L_fixed = 500;             // Fissiamo la blocksize a 500
    int N_max = M / L_fixed;       // Massimo 1000 blocchi disponibili
    
    // Pre-calcoliamo le medie di ciascuno dei 1000 blocchi per efficienza
    vector<double> block_means(N_max, 0.0);
    for(int i = 0; i < N_max; i++) {
        double sum = 0;
        for(int j = 0; j < L_fixed; j++) {
            sum += energies[i*L_fixed + j];
        }
        block_means[i] = sum / (double)L_fixed;
    }

    // Variamo il numero di blocchi N da 10 fino a 1000
    for(int N = 10; N <= N_max; N += 10) {
        double sum_av = 0;
        double sum_av2 = 0;
        
        // Calcoliamo media e varianza usando solo i primi N blocchi
        for(int i = 0; i < N; i++) {
            sum_av += block_means[i];
            sum_av2 += block_means[i] * block_means[i];
        }
        
        double glob_av = sum_av / (double)N;
        double glob_av2 = sum_av2 / (double)N;
        
        // Incertezza sulla stima finale (sensibilità)
        double err = sqrt(abs(glob_av2 - glob_av*glob_av) / (double)(N - 1));

        OutSens << N << "\t" << err << endl;
    }   
    OutSens.close();

    cout << "Analisi completata. File salvati in ../output/" << endl;
}
