CC = g++
CFLAGS = -g -Wall -Wextra -Wfloat-equal -Werror -pedantic -std=c++11

pr: main.o functions.o chebyshev.o
	$(CC) main.o functions.o chebyshev.o -o pr

main.o: main.cpp functions.hpp chebyshev.hpp
	$(CC) $(CFLAGS) -c main.cpp

functions.o: functions.cpp functions.hpp
	$(CC) $(CFLAGS) -c functions.cpp

chebyshev.o: chebyshev.cpp functions.hpp chebyshev.hpp
	$(CC) $(CFLAGS) -c chebyshev.cpp

clean:
	rm -f *.o *.stackdump pr