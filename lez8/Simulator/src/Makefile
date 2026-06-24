CC = g++
CFLAGS = -Wall -O3 --std=c++14

# File oggetto condivisi
OBJS = random.o 

all: vmc sa

# Target per VMC (Esercizio 8.1)
vmc: main_8_1.o $(OBJS)
	$(CC) $(CFLAGS) main_8_1.o $(OBJS) -o vmc.exe

# Target per SA (Esercizio 8.2)
sa: main_8_2.o $(OBJS)
	$(CC) $(CFLAGS) main_8_2.o $(OBJS) -o sa.exe

# Regole di compilazione per i singoli file oggetto
# Qui i file .h appaiono come dipendenze dopo i file .cpp
main_8_1.o: main_8_1.cpp main_8_1.h random.h
	$(CC) -c $(CFLAGS) main_8_1.cpp -o main_8_1.o

main_8_2.o: main_8_2.cpp main_8_2.h random.h
	$(CC) -c $(CFLAGS) main_8_2.cpp -o main_8_2.o

random.o: random.cpp random.h
	$(CC) -c $(CFLAGS) random.cpp -o random.o

# Pulizia dei binari nella cartella corrente
clean:
	rm -f *.o *.exe

# Pulizia dei file di output nella cartella superiore
remove:
	rm -f ../output/*