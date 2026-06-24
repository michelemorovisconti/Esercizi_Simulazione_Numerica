#ifndef __VMC_H__
#define __VMC_H__

#include "random.h"

// Variabili di simulazione VMC
Random rnd;
int nblk, nstep, nstep_eq;
double mu, sigma, delta, x;
double accepted, attempted;

// Variabili per il Data Blocking VMC
double blk_av, blk_norm;
double glob_av, glob_av2;
double stima_H, err_H;

// Variabili per il Simulated Annealing
double T_init, cooling_rate, delta_sa;
int sa_steps, temp_steps;

// Funzioni VMC
void Input();
double Vpot(double x);
double EvalPsi(double x, double mu, double sigma);
double LocalEnergy(double x, double mu, double sigma);
void OptimizeStep();
void Equilibrate();
void Move();
void Reset(int iblk);
void Measure();
void Averages(int iblk);
double Error(double sum, double sum2, int iblk);

// Funzioni SA
double RunVMC();
void SimulatedAnnealing();

#endif