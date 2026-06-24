# =====================================================================
# Makefile per l'Esercitazione 10 - TSP con Algoritmo Genetico Parallelo
# =====================================================================

# Compilatore per C++ con supporto MPI
CXX = mpicxx

# Flag di compilazione:
# -Wall: attiva tutti gli avvisi del compilatore
# -O3: ottimizzazione massima del codice (fondamentale per simulazioni numeriche)
# -std=c++11: standard C++ utilizzato
CXXFLAGS = -Wall -O3 -std=c++11

# Nome dell'eseguibile finale
TARGET = main.exe

# File sorgenti e file oggetto corrispondenti
SRCS = main.cpp TSP.cpp
OBJS = $(SRCS:.cpp=.o)

# Target di default (viene eseguito digitando solo 'make')
all: $(TARGET)

# Regola per generare l'eseguibile finale linkando i file oggetto
$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJS)

# Regola generica per compilare i file .cpp in file oggetto .o
%.o: %.cpp TSP.h
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Target per la pulizia dei file temporanei e dell'eseguibile
clean:
	rm -f $(OBJS) $(TARGET)

# Indica a make che 'all' e 'clean' non sono file reali
.PHONY: all clean
