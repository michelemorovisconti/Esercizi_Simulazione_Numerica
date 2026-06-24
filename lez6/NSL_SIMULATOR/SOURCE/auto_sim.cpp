#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <sstream>
#include <iomanip>
#include <cstdlib>

using namespace std;

// Funzione per estrarre l'ultima riga dei file DAT
void extract_data(string filename, double &ave, double &err) {
    ifstream in(filename);
    ave = 0.0; err = 0.0;
    if(!in.is_open()) return;

    string line, last_line;
    while(getline(in, line)) {
        if(line.find_first_not_of(" \t\r\n") != string::npos) {
            last_line = line;
        }
    }
    in.close();

    if(!last_line.empty()) {
        stringstream ss(last_line);
        int blk; double val;
        ss >> blk >> val >> ave >> err;
    }
}

// Funzione per scrivere input.dat 
void write_input(int sim_type, double h, int restart, double temp, int nblocks, int nsteps) {
    ofstream in_file("../INPUT/input.dat");
    in_file << "SIMULATION_TYPE\t" << sim_type << " 1.0 " << h << "\n";
    in_file << "RESTART\t" << restart << "\n";
    in_file << "TEMP\t" << fixed << setprecision(2) << temp << "\n";
    in_file << "NPART\t50\n";
    in_file << "RHO\t1.0\n";
    in_file << "R_CUT\t0.0\n";
    in_file << "DELTA\t0.0\n";
    in_file << "NBLOCKS\t" << nblocks << "\n"; // Parametrizzato
    in_file << "NSTEPS\t" << nsteps << "\n";   // Parametrizzato
    in_file << "ENDINPUT";
    in_file.close();
}

int main() {
    int sim_type;
    double h, T_start, T_end, T_step;

    // 1. RICHIESTA PARAMETRI
    cout << "=== AUTOMAZIONE NSL ISING ===" << endl;
    cout << "Seleziona Algoritmo (2 = Metropolis, 3 = Gibbs): ";
    cin >> sim_type;
    cout << "Valore campo magnetico H (es. 0.0 o 0.02): ";
    cin >> h;
    cout << "Temperatura di partenza (es. 2.0): ";
    cin >> T_start;
    cout << "Temperatura finale (es. 0.5): ";
    cin >> T_end;
    cout << "Step di temperatura (es. 0.1 - inserisci un valore positivo): ";
    cin >> T_step;

    // Creazione percorsi dinamici
    string algo = (sim_type == 2) ? "Metro" : "Gibbs";
    string h_str = (h == 0.0) ? "0.0" : "0.02";
    string folder_name = algo + "_h" + h_str;
    string base_path = "../OUTPUT/RESULTS/" + folder_name;

    // Creazione cartella principale e sottocartella CONFIGS
    system(("mkdir -p " + base_path + "/CONFIGS").c_str());

    string result_file = base_path + "/Dati_" + folder_name + ".txt";

    // Inizializza file risultati
    ofstream out(result_file);
    out << "# T \t U_ave \t U_err \t Cv_ave \t Cv_err \t Chi_ave \t Chi_err \t M_ave \t M_err\n";
    out.close();

    // 2. PREPARAZIONE INIZIALE (Copia CONFIG/config.ising in CONFIG/config.xyz)
    cout << "\n[Setup] Preparazione file di configurazione spaziale..." << endl;
    system("cp ../INPUT/CONFIG/config.ising ../INPUT/CONFIG/config.xyz");

    // 3. EQUILIBRAZIONE
    cout << "[Equilibrazione] Termalizzazione a T = " << T_start << " in corso..." << endl;
    write_input(sim_type, h, 0, T_start, 1, 2000); // RESTART 0
    system("make remove"); // Pulisce i vecchi output
    int ret = system("./simulator.exe");
    if (ret != 0) {
        cerr << "ERRORE CRITICO durante l'equilibrazione!" << endl;
        return 1;
    }
    cout << "[Equilibrazione] Completata con successo!" << endl;

    // 4. CICLO DI SIMULAZIONE
    // Uso una tolleranza (1e-5) per via dei problemi di arrotondamento dei double (es. 0.50000001)
    for (double T = T_start; T >= T_end - 1e-5; T -= T_step) {
        cout << "\n-> Avvio misura per T = " << fixed << setprecision(2) << T << "..." << flush;

        // Copia configurazione spin dalla simulazione precedente (eq o step prima)
        system("cp ../OUTPUT/CONFIG/config.spin ../INPUT/CONFIG/config.spin");
        
        // Pulisce l'ambiente di output (make remove cancella OUTPUT/*.* ma fa salva RESULTS/)
        system("make remove");

        // Scrive nuovo input.dat per la misura vera e propria
        write_input(sim_type, h, 1, T, 50, 4000); // RESTART 1

        // Esegue simulazione
        system("./simulator.exe");

        // Estrazione Dati
        double u_ave, u_err, cv_ave, cv_err, chi_ave, chi_err, m_ave, m_err;
        extract_data("../OUTPUT/total_energy.dat", u_ave, u_err);
        extract_data("../OUTPUT/specific_heat.dat", cv_ave, cv_err);
        extract_data("../OUTPUT/susceptibility.dat", chi_ave, chi_err);
        extract_data("../OUTPUT/magnetization.dat", m_ave, m_err);

        // Salvataggio nel file testuale dentro RESULTS
        ofstream out_append(result_file, ios::app);
        out_append << fixed << setprecision(2) << T << "\t"
                   << setprecision(6) << u_ave << "\t" << u_err << "\t"
                   << cv_ave << "\t" << cv_err << "\t"
                   << chi_ave << "\t" << chi_err << "\t"
                   << m_ave << "\t" << m_err << "\n";
        out_append.close();

        // Salvataggio configurazioni spin
        stringstream ss_temp;
        ss_temp << fixed << setprecision(2) << T;
        string config_save_name = base_path + "/CONFIGS/config_T" + ss_temp.str() + ".spin";
        system(("cp ../OUTPUT/CONFIG/config.spin " + config_save_name).c_str());

        cout << " Fatto! Dati e Config salvati." << endl;
    }

    cout << "\n=== SIMULAZIONE COMPLETATA ===" << endl;
    cout << "Tutti i risultati sono al sicuro in: " << result_file << endl;

    return 0;
}