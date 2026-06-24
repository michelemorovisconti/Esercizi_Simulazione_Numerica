#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <algorithm> // Per la funzione std::max
#include "random.h"

using namespace std;

// Funzione utile per calcolare l'errore statistico
double error(double ave, double ave2, int n) {
    if (n == 0) return 0.0;
    else return sqrt((ave2 - pow(ave, 2)) / n);
}
 
int main (int argc, char *argv[]){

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

   // ==========================================
   // PARAMETRI 
   // ==========================================
   double S0 = 100.0;     // Prezzo iniziale
   double T = 1.0;        // Tempo di scadenza
   double K = 100.0;      // Strike price
   double r = 0.1;        // Tasso di interesse risk-free
   double sigma = 0.25;   // Volatilita'
   
   int M = 100000;        // Numero totale di simulazioni (M >= 10^4)
   int N = 100;           // Numero di blocchi
   int L = M / N;         // Simulazioni per blocco
   int steps = 100;       // Intervalli temporali per il metodo discretizzato
   double dt = T / steps; // Ampiezza del singolo passo temporale

   // Variabili per i risultati globali (somma e somma dei quadrati)
   double sum_call_dir = 0, sum2_call_dir = 0;
   double sum_put_dir = 0,  sum2_put_dir = 0;
   double sum_call_dis = 0, sum2_call_dis = 0;
   double sum_put_dis = 0,  sum2_put_dis = 0;

   // File di output
   ofstream out_call_dir("call_direct.dat");
   ofstream out_put_dir("put_direct.dat");
   ofstream out_call_dis("call_discrete.dat");
   ofstream out_put_dis("put_discrete.dat");

   // ==========================================
   // CICLO DI DATA BLOCKING
   // ==========================================
   for(int i = 0; i < N; i++){
       
       double blk_call_dir = 0, blk_put_dir = 0;
       double blk_call_dis = 0, blk_put_dis = 0;

       // Ciclo interno al singolo blocco
       for(int j = 0; j < L; j++){
           
           // 1. CAMPIONAMENTO DIRETTO
           // Estraiamo Z ~ N(0,1)
           double Z = rnd.Gauss(0.0, 1.0);
           // Calcoliamo S(T) diretto
           double ST_dir = S0 * exp((r - 0.5 * pow(sigma, 2)) * T + sigma * Z * sqrt(T));
           
           // Calcoliamo i profitti scontati per Call e Put (Diretto)
           blk_call_dir += exp(-r * T) * max(0.0, ST_dir - K);
           blk_put_dir  += exp(-r * T) * max(0.0, K - ST_dir);


           // 2. CAMPIONAMENTO DISCRETIZZATO
           double ST_dis = S0;
           for(int k = 0; k < steps; k++){
               double Z_step = rnd.Gauss(0.0, 1.0);
               ST_dis = ST_dis * exp((r - 0.5 * pow(sigma, 2)) * dt + sigma * Z_step * sqrt(dt));
           }
           
           // Calcoliamo i profitti scontati per Call e Put (Discretizzato)
           blk_call_dis += exp(-r * T) * max(0.0, ST_dis - K);
           blk_put_dis  += exp(-r * T) * max(0.0, K - ST_dis);
       }

       // Medie del blocco
       blk_call_dir /= L;
       blk_put_dir  /= L;
       blk_call_dis /= L;
       blk_put_dis  /= L;

       // Aggiorniamo gli accumulatori globali
       sum_call_dir += blk_call_dir;
       sum2_call_dir += pow(blk_call_dir, 2);
       
       sum_put_dir += blk_put_dir;
       sum2_put_dir += pow(blk_put_dir, 2);

       sum_call_dis += blk_call_dis;
       sum2_call_dis += pow(blk_call_dis, 2);

       sum_put_dis += blk_put_dis;
       sum2_put_dis += pow(blk_put_dis, 2);

       // Calcolo medie progressive ed errori per stamparli su file
       double prog_call_dir = sum_call_dir / (i + 1);
       double err_call_dir = error(prog_call_dir, sum2_call_dir / (i + 1), i);
       out_call_dir << i + 1 << "\t" << prog_call_dir << "\t" << err_call_dir << endl;

       double prog_put_dir = sum_put_dir / (i + 1);
       double err_put_dir = error(prog_put_dir, sum2_put_dir / (i + 1), i);
       out_put_dir << i + 1 << "\t" << prog_put_dir << "\t" << err_put_dir << endl;

       double prog_call_dis = sum_call_dis / (i + 1);
       double err_call_dis = error(prog_call_dis, sum2_call_dis / (i + 1), i);
       out_call_dis << i + 1 << "\t" << prog_call_dis << "\t" << err_call_dis << endl;

       double prog_put_dis = sum_put_dis / (i + 1);
       double err_put_dis = error(prog_put_dis, sum2_put_dis / (i + 1), i);
       out_put_dis << i + 1 << "\t" << prog_put_dis << "\t" << err_put_dis << endl;
   }

   out_call_dir.close();
   out_put_dir.close();
   out_call_dis.close();
   out_put_dis.close();

   rnd.SaveSeed();
   return 0;
}