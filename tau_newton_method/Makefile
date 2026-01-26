CC = g++
CFLAGS = -g -Wall -Wextra -Wfloat-equal -Werror -pedantic -std=c++11

pr: main.o functions.o newton_tau.o
	$(CC) main.o functions.o newton_tau.o -o pr

main.o: main.cpp functions.hpp newton_tau.hpp
	$(CC) $(CFLAGS) -c main.cpp

functions.o: functions.cpp functions.hpp
	$(CC) $(CFLAGS) -c functions.cpp

newton_tau.o: newton_tau.cpp functions.hpp newton_tau.hpp
	$(CC) $(CFLAGS) -c newton_tau.cpp

clean:
	rm -f *.o *.stackdump pr