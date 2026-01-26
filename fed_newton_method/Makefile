CC = g++
CFLAGS = -g -Wall -Wextra -Wfloat-equal -Werror -pedantic -std=c++11

pr: main.o functions.o fedorenko.o
	$(CC) main.o functions.o fedorenko.o -o pr

main.o: main.cpp functions.hpp fedorenko.hpp
	$(CC) $(CFLAGS) -c main.cpp

functions.o: functions.cpp functions.hpp
	$(CC) $(CFLAGS) -c functions.cpp

fedorenko.o: fedorenko.cpp functions.hpp fedorenko.hpp
	$(CC) $(CFLAGS) -c fedorenko.cpp

clean:
	rm -f *.o *.stackdump pr