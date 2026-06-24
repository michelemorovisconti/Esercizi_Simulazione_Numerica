# Variabili del compilatore
CXX = g++
CXXFLAGS = -Wall -O3 -std=c++11

# Nome dell'eseguibile finale
TARGET = tsp_solver

# File sorgente e oggetti
SRCS = main.cpp TSP.cpp
OBJS = $(SRCS:.cpp=.o)
HEADERS = TSP.h

# Target principale: compila tutto
all: $(TARGET)

# Link dell'eseguibile
$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(OBJS) -o $(TARGET)

# Compilazione dei file oggetto
%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Target per eseguire il programma
run: $(TARGET)
	./$(TARGET)

# Target per pulire i file compilati e i dati generati
clean:
	rm -f $(OBJS) $(TARGET) *.dat

# Target per pulire solo i file oggetto
clean_obj:
	rm -f $(OBJS)

.PHONY: all run clean clean_obj