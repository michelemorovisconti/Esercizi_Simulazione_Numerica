#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <iomanip>
#include "main_8_2.h"

using namespace std;

int main(int argc, char *argv[]) {
    // 1. Inizializzazione input
    Input();

    // 2. Esecuzione del Simulated Annealing
    SimulatedAnnealing();

    return 0;
}

void Input() {
    ifstream ReadInput, ReadSeed, ReadPrimes;
    string property;

    int p1, p2;
    ReadPrimes.open("../input/Primes");
    ReadPrimes >> p1 >> p2;
    ReadPrimes.close();

    int seed[4];
    ReadSeed.open("../input/seed.in");
    ReadSeed >> seed[0] >> seed[1] >> seed[2] >> seed[3];
    rnd.SetRandom(seed, p1, p2);
    ReadSeed.close();

    ReadInput.open("../input/input.dat");
    if(!ReadInput.is_open()) {
        cerr << "ERRORE: Impossibile aprire ../input/input.dat" << endl;
        exit(-1);
    }

    while (ReadInput >> property) {
        if( property == "mu" ) ReadInput >> mu;
        else if( property == "sigma" ) ReadInput >> sigma;
        else if( property == "delta" ) ReadInput >> delta;
        else if( property == "x" ) ReadInput >> x;
        else if( property == "blk" ) ReadInput >> nblk;
        else if( property == "step" ) ReadInput >> nstep;
        else if( property == "step_eq" ) ReadInput >> nstep_eq;
        else if( property == "T_init" ) ReadInput >> T_init;
        else if( property == "cooling_rate" ) ReadInput >> cooling_rate;
        else if( property == "delta_sa" ) ReadInput >> delta_sa;
        else if( property == "sa_steps" ) ReadInput >> sa_steps;
        else if( property == "temp_steps" ) ReadInput >> temp_steps;
        else cerr << "ATTENZIONE: voce di input non riconosciuta (" << property << ")" << endl;
    }
    ReadInput.close();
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
    double kin = -0.5 * (d2psi_plus + d2psi_minus) / psi; 
    
    return kin + Vpot(x);
}

void OptimizeStep() {
    // Calibrazione "light" per il Simulated Annealing
    int opt_steps = 200; // Poche centinaia di step sono sufficienti per una stima
    int max_cycles = 5;  // Massimo 5 tentativi di correzione (invece di 15)
    
    for(int i = 0; i < max_cycles; i++) {
        accepted = 0; 
        attempted = 0;
        
        // Fai un breve blocco di test
        for(int j = 0; j < opt_steps; j++) {
            Move();
        }
        
        double acc_rate = accepted / attempted;
        
        // Correzione più dolce (5% di variazione invece del 10%)
        if(acc_rate > 0.55) delta *= 1.05; // Allarga leggermente
        if(acc_rate < 0.45) delta /= 1.05; // Stringi leggermente
        
        // Se siamo nel range ottimale, interrompi subito la calibrazione
        if(acc_rate >= 0.45 && acc_rate <= 0.55) break;
    }
}

void Equilibrate() {
    for(int i=0; i<nstep_eq; i++) Move();
    accepted = 0; attempted = 0;
}

void Move() {
    double x_new = x + delta * (rnd.Rannyu() - 0.5);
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
    double eloc = LocalEnergy(x, mu, sigma);
    blk_av += eloc;
    blk_norm += 1.0;
}

void Reset(int iblk) {
    if(iblk == 1) { glob_av = 0; glob_av2 = 0; }
    blk_av = 0; blk_norm = 0;
}

void Averages(int iblk) {
    stima_H = blk_av / blk_norm;
    glob_av += stima_H;
    glob_av2 += stima_H * stima_H;
    err_H = Error(glob_av, glob_av2, iblk);
}

double Error(double sum, double sum2, int iblk) {
    if(iblk <= 1) return 0.0;
    else return sqrt(abs(sum2/(double)iblk - pow(sum/(double)iblk, 2)) / (double)(iblk-1));
}

// === WRAPPER VMC ===
double RunVMC() {
    OptimizeStep();
    Equilibrate();
    
    for(int iblk=1; iblk <= nblk; iblk++) {
        Reset(iblk);
        for(int istep=1; istep <= nstep; istep++) {
            Move();
            Measure();
        }
        Averages(iblk);
    }
    return glob_av / double(nblk); // Ritorna l'energia media finale
}

// === SIMULATED ANNEALING ===
void SimulatedAnnealing() {
    ofstream SA_out("../output/SA_trajectory.dat");
    SA_out << "Temp\tmu\tsigma\tEnergy" << endl;

    cout << "Avvio Simulated Annealing..." << endl;
    double T = T_init;
    
    // Energia di partenza
    double E_old = RunVMC();
    
    for(int i=0; i<temp_steps; i++) {
        int accepted_sa = 0;
        
        for(int j=0; j<sa_steps; j++) {
            // Proposta mossa SA con riflessione (valore assoluto)
            double mu_old = mu;
            double sigma_old = sigma;
            
            mu = abs(mu + delta_sa * (rnd.Rannyu() - 0.5));
            sigma = abs(sigma + delta_sa * (rnd.Rannyu() - 0.5));
            
            // Valuta la nuova energia eseguendo il VMC
            double E_new = RunVMC();
            
            // Metropolis per l'accettazione SA
            double p = exp(-(E_new - E_old) / T);
            if(rnd.Rannyu() <= p) {
                E_old = E_new;
                accepted_sa++;
            } else {
                mu = mu_old;       // Rigetta: ripristina parametri
                sigma = sigma_old; // Rigetta: ripristina parametri
            }
            
            SA_out << T << "\t" << mu << "\t" << sigma << "\t" << E_old << endl;
        }
        cout << "Temp: " << T << " | Accettazione SA: " << (double)accepted_sa/sa_steps 
             << " | mu: " << mu << " | sigma: " << sigma << " | E: " << E_old << endl;
             
        T *= cooling_rate; // Abbassa la temperatura
    }
    SA_out.close();
    
    cout << "\nOttimizzazione completata!" << endl;
    cout << "Miglior mu: " << mu << endl;
    cout << "Miglior sigma: " << sigma << endl;
    cout << "Miglior Energia: " << E_old << endl;
}