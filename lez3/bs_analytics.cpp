#include <iostream>
#include <fstream>
#include <cmath>

using namespace std;

// Funzione cumulativa della Gaussiana
double N(double x) {
    return 0.5 * (1.0 + erf(x / sqrt(2.0)));
}

// Calcolo esatto di Black-Scholes per Call e Put
void black_scholes(double S0, double K, double T, double r, double sigma, double &C, double &P) {
    if (T < 1e-8) T = 1e-8;
    if (sigma < 1e-8) sigma = 1e-8;
    
    double d1 = 1.0 / (sigma * sqrt(T)) * (log(S0 / K) + (r + pow(sigma, 2) / 2.0) * T);
    double d2 = d1 - sigma * sqrt(T);
    
    C = S0 * N(d1) - K * exp(-r * T) * N(d2);
    P = S0 * (N(d1) - 1.0) - K * exp(-r * T) * (N(d2) - 1.0);
}

int main() {
    // Parametri base
    double S0_base = 100.0, K_base = 100.0;
    double r_base = 0.1, T_base = 1.0, sigma_base = 0.25;
    double C, P;
    int points = 200;

    // 1. Dati per Vega (Volatilità)
    ofstream out_vega("bs_vega.dat");
    for (int i = 0; i < points; i++) {
        double sigma = 0.01 + i * (0.80 - 0.01) / (points - 1);
        black_scholes(S0_base, K_base, T_base, r_base, sigma, C, P);
        out_vega << sigma << "\t" << C << "\t" << P << endl;
    }
    out_vega.close();

    // 2. Dati per Theta (Tempo)
    ofstream out_theta("bs_theta.dat");
    for (int i = 0; i < points; i++) {
        double T = 0.003 + i * (2.0 - 0.003) / (points - 1);
        black_scholes(S0_base, K_base, T, r_base, sigma_base, C, P);
        out_theta << T << "\t" << C << "\t" << P << endl;
    }
    out_theta.close();

    // 3. Dati per Moneyness (S0/K)
    ofstream out_money("bs_moneyness.dat");
    for (int i = 0; i < points; i++) {
        double moneyness = 0.5 + i * (1.5 - 0.5) / (points - 1);
        double S0 = K_base * moneyness;
        black_scholes(S0, K_base, T_base, r_base, sigma_base, C, P);
        out_money << moneyness << "\t" << C << "\t" << P << endl;
    }
    out_money.close();

    // 4. Dati per Rho (Tasso r)
    ofstream out_rho("bs_rho.dat");
    for (int i = 0; i < points; i++) {
        double r = 0.0 + i * (0.2 - 0.0) / (points - 1);
        black_scholes(S0_base, K_base, T_base, r, sigma_base, C, P);
        out_rho << r << "\t" << C << "\t" << P << endl;
    }
    out_rho.close();

    // 5. Dati per la Superficie 3D (S0 e T)
    ofstream out_surf("bs_surface.dat");
    int grid_points = 50;
    for (int i = 0; i < grid_points; i++) {
        double S0 = 50.0 + i * (150.0 - 50.0) / (grid_points - 1);
        for (int j = 0; j < grid_points; j++) {
            double T = 0.01 + j * (2.0 - 0.01) / (grid_points - 1);
            black_scholes(S0, K_base, T, r_base, sigma_base, C, P);
            out_surf << S0 << "\t" << T << "\t" << C << endl;
        }
    }
    out_surf.close();

    cout << "Generazione dati completata con successo!" << endl;
    return 0;
}