CC = g++
CFLAGS = -g -Wall -Wextra -Wfloat-equal -Werror -pedantic -std=c++11

pr: main.o functions.o spline.o
	$(CC) main.o functions.o spline.o -o pr

main.o: main.cpp functions.hpp
	$(CC) $(CFLAGS) -c main.cpp

functions.o: functions.cpp functions.hpp
	$(CC) $(CFLAGS) -c functions.cpp

spline.o: spline.cpp functions.hpp
	$(CC) $(CFLAGS) -c spline.cpp

clean:
	rm -f *.o *.stackdump pr